# Where the opposed readings of run 006 lie

`probe50.rows.tsv`, `probe50.introns.tsv`, and `probe50.summary.json` are made by `docs/dev/benchmarks/reading_places.py`, whose first lines explain the columns, from two tables of run 006 that are in this repository and from the annotation that run 005 prepared:

```sh
python docs/dev/benchmarks/reading_places.py \
    --rows docs/dev/run-reports/006/reads/probe50.opposed.tsv \
    --junctions fly.junctions.tsv --transcripts fly.transcripts.tsv \
    --calls docs/dev/run-reports/006/compare/probe50.junctions.tsv \
    --out docs/dev/benchmarks/opposed_readings/probe50
```

The two tables of the annotation are not in the repository. They were copied from the cluster, and their checksums are those that the report of run 005 records (`docs/dev/run-reports/005/left-on-cluster.tsv`). The summary holds the checksum of every input. **Ran here, on 11 December 2026, and not on the cluster. Made again the same day after the review,** which found that the count of introns broke a tie by the alphabet, that a pattern of two exons was read as a gene without an intron, and that a base in an exon could hide an intron of another transcript. Run specification 011 asks the cluster to make the tables again and to do the same for every reading that run 006 compared and for every row of its evidence.

## Why

Run 006 kept 133 junctions whose reads mostly hold the intron at the gene by run 003. The two rules disagree on 11,309 readings, the "opposed" ones: run 003 said the read holds the intron, and the genome stage says the read bases at the junction are `elsewhere` (11,237) or at the gene without the intron (72). 9,060 of them are of junctions with that majority. The review agent drew twelve of them, and none looked like a read of a retrocopy. Twelve are a sample. The review agent asked for the same look at all of them, with the row-level table kept and the columns descriptive.

`elsewhere` says that the two read bases, 50 bases out on either side of the junction, are not at the intron of the gene. It does not say where they are. This says where, by the annotation.

## What the tables say (ran)

**Every one of the 11,309 readings lies on the contig of its gene, within 100,000 bases of the intron.** None is on another contig. 149 lie within 100 bases, 1,185 more within 1,000, 7,789 more within 10,000, and 2,186 beyond that.

A pattern is where the two probe bases lie, and says nothing of what is between them.

| Where the two probe bases lie | Readings | Read names | Introns where more than half of the read names are so |
|---|---:|---:|---:|
| One in an exon of another gene, the other inside another gene and in no exon | 4,702 | 2,211 | 62 |
| Both in exons of other genes | 3,103 | 1,719 | 30 |
| Both in exons of the gene itself | 2,991 | 726 | 20 |
| One in an exon of the gene itself, the other inside it and in no exon | 224 | 140 | 2 |
| Both in no gene | 224 | 178 | 4 |
| Both inside the gene itself and in no exon | 65 | 65 | 1 |

The readings are of 4,771 read names, 221 transcript junctions, and 120 introns of 94 genes. A read name can have readings of two kinds, so the third column adds up to more than 4,771. One intron has no pattern with more than half of its read names (CG32823: four read names, two and two).

What the annotation adds to each pattern:

- **In all 4,702 readings of the first row, the base that is in no exon lies in an annotated intron of the same gene whose exon holds the other base.** That intron has a median length of 66 bases, 4,067 of the 4,702 are of 100 bases or fewer, and 4,245 of 150 or fewer. They are 143 pairs of a gene and another gene. This is what five of the twelve drawn readings showed, and it fits what the review agent read off them: an insertion of about the other gene's intron length, 10 to 20 transcript bases from the junction.
- **In all 3,103 readings of the second row, one gene has an exon at both bases.** In 2,943 of them no annotated intron of that gene lies between the two bases, and in 160 one or more does. Whether a gene has no intron there is a statement about the gene that these two bases do not carry.
- **Of the 2,991 readings of the third row, 2,200 have a base that is also in an annotated intron of the gene,** of another of its transcripts. CG33196 alone has 1,919 readings of this row.
- **Every junction of these readings is in run 006's comparison and is still called at probe 50,** all 221. 9,060 of the readings are of junctions whose reads mostly hold the intron by run 003, 1,416 of junctions whose reads mostly map elsewhere, 569 of `intron_deleted`, 236 of junctions without a majority, and 28 of `conflicting`. So the majority of a junction does not say what a single read of it is: 1,416 readings on which the two rules disagree are of junctions labeled `mapped_elsewhere`.

## The genes of the twelve drawn readings

All the opposed readings of each gene come out as its drawn reading was read by hand (`docs/dev/run-reports/006/review/`):

| Gene | Opposed readings | Where the two bases lie | The other gene |
|---|---:|---|---|
| CG14205 | 62 | 58 an exon of the other gene and its intron of 60 bases, 4 two of its exons with that intron between | CG14219 |
| CG5887 | 30 | an exon of the other gene and its intron of 118 bases | CG5925 |
| CG10842 | 8 | an exon of the other gene and its intron of 57 bases | CG10843 |
| CG2060 | 35 | an exon of the other gene and its intron of 54 bases | CG2062 |
| CG13794 | 292 | an exon of the other gene and its intron of 59 or 57 bases (one reading at CG33296) | CG13795 |
| CG12519 | 140 | an exon of the other gene and its intron of 55 bases | CR33940 |
| CG7333 | 89 | exons of the other gene, with no annotated intron of it between | CG16727 |
| CG13063 | 188 | exons of the other gene, with no annotated intron of it between | CG13043 |
| CG12047 | 28 | exons of the gene itself | |
| CG33196 | 2,017 | 1,919 exons of the gene itself, 98 an exon of it and a base in no exon | |
| CG40196 | 72 | exons of the gene itself | |

The intron lengths of the first five are those that the review agent gave for the neighbors from the annotation (60, 118, 57, 54, and 57). CG12519, which I had left unclear, has the same pattern at a non-coding gene.

## What this does not show

- **It says where bases lie and not where a read came from.** A gene at a place is not thereby a paralog, and an annotated intron of a neighbor near the place is not thereby the insertion in the read. To attribute an insertion, its read bases have to be followed into the genome and set against the neighbor's intron, with strand and ends. That is not done here.
- **These readings are chosen, and there is nothing to set them against yet.** They are the readings on which two rules disagree, of the reads that run 003 examined, and run 003 stopped at 200 reads for 227 of the 1,501 junctions. They give no rate of anything. Run 006 compared 179,649 readings, of which 162,553 are the same by both rules and 5,787 are neither. Where those lie is not in the repository, and run specification 011 gets it, reading by reading.
- **One probe distance.** At 50 bases a neighbor's intron shows as one base in its exon and one in its intron only when that intron begins within 50 read bases of the junction.
- **The annotation decides the names.** A gene that the annotation lacks is "no gene" here, and an exon of one transcript counts as an exon of the gene. A base inside a gene and in no exon is not thereby in an intron, which is why the annotated introns are told apart.
- **Nothing here changes a call.** The stage, its defaults, and run 006's result are as they were.
