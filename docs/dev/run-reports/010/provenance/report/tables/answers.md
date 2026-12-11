1. **Step B.** 87,315,431 mapped records to the transcripts (30,694,240 primary, 56,621,191 supplementary) and 78,941,969 to the genome (78,362,603 primary, 579,366 supplementary). No secondary record in either. **[ran]**

2. **Step C.** In both alignments no record has an `XA` tag, `XA_places_added` is 0, and `SA_places_without_a_record` is 0: every audited `SA` entry had a corresponding alignment record (1,177,239,852 entries in the archived alignment and 1,334,758,502 in the new one). So step G was not run. **[ran]**

3. **Step D.** 99,435 records of 51,509 molecules cross a junction. 495 junctions have ten molecules, in 179 genes. **[ran]**

4. **Step E.** No genome record is of another length. Of the 73,736 pairs of a molecule and a junction, 62,729 are `elsewhere` (85.1%), 7,251 hold the intron at the gene and do not count, 927 lack it there, 269 are unclear, and 2,560 are `not_aligned`. After the stage 370 of 495 junctions meet the minimum, 184 of 240 introns, and 134 of 187 genes by an intron. On resolved molecules alone: 363 junctions and 179 introns. **[ran]**

5. **Step F.** 4,562 of 51,509 molecules have a row at two or more genes, and 4,495 count for two or more. 31 of the 184 called introns, in 28 of the 134 called genes, have a supporting molecule with a row at another gene. Without the molecules that fit another gene better, 184 introns (by edit) and 183 (by edit and clips) would still meet the minimum. Under the stricter rule, which counts a molecule if no mate supporting this intron also has a competing junction record at another gene, or if the within-mate comparison favors this gene: 176 and 175. This describes, and it is no rule. **[ran]**

6. **Step H.** The three tables of the paralog benchmark equal the committed ones from the third line on. **[ran]**
