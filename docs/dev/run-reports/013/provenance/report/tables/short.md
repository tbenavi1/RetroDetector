**Nothing in this run is a surprise as the specification defines one.** Every check of steps A, B, C, D, E, and I passed, and no job ended early. **[ran]**

**One thing to look at, which the specification does not ask for.** In part S, the genome record of every one of the 37 changed rows has read bases aligned to between 19 and 107 bases of the intron, by its CIGAR. The rule after the change calls these rows `unclear`, and 22 molecules count as support through them. In the transcript records, 36 of the 37 rows are crossed by a deletion at the junction (section 12). I counted the bases of the intron with a script of my own, after the job (section 10). It describes records and is no measure of accuracy. **[ran]**

1. **Part S, a probe of 10: 37 of 100,269 rows change, all from `parent_with_intron` to `unclear`.** No other column differs. The rows are of 27 molecules at 3 introns of 2 genes. 22 of the molecules count as support after the change and did not before, at 2 introns that are called before and after. The other 5 counted already, through another row. **[ran]**

2. **No call changes in part S.** 184 introns of 134 genes are called before and after, and 179 introns of 129 genes on resolved molecules alone. No intron and no gene is gained or lost, and no intron loses a molecule. The junctions that meet the minimum are 370 of 495, as in run 010. **[ran]**

3. **Every changed row of part S is explained by one record.** `intron_aligned` is 1 in 23 of them, 5 in 1 of them, 7 in 13 of them, and `intron_skipped` is 0 in 36. **[ran]**

4. **Part L, a probe of 50: no row changes.** The rows before the change are those of run 009 byte for byte, and the three tables of the stage are the same before and after. 767 junctions of 1,501 meet the minimum, 351 introns and 219 genes are called, as in run 009. **[ran]**

5. **The control of step B gives the tables of run 010 byte for byte,** all three, with the code as it was just before the change. The evidence made again with today's code (step C) is that of run 010 byte for byte, and so are the genome records (step D). **[ran]**

6. **Step E passed all its checks:** the three input checks, one sample at both stages, and the commit after at both stages. **[ran]**

7. **Steps G and H ran,** since the three tables of step E differ from those of step B. **The molecules between genes (step G) are as run 010 reported them:** the summary has the same value for every key, and the table of introns differs in 2 rows, which are the two introns with more supporting molecules. **[ran]**

8. **The read bases at the junction (step H): every condition keeps the calls that part S of run report 012 gave it.** The introns and the genes that keep their call are the same introns and genes under every condition, compared as sets. What differs is the count of rows and molecules that count: 90,619 rows against 90,582, and 54,447 pairs of a molecule and an intron against 54,425. **[ran]**


This run measures no accuracy. A row that is now `unclear` counts as support because nothing is shown of it, and it is not thereby a read of a copy. **[read]** (the specification)
