The comparison printed, on standard error (`provenance/run-logs/D.compare.txt`): **[ran]**

```
as_now: 0 of 100269 rows rejected, 0 of 54425 molecules at an intron lost, 184 of 184 introns still called
aligned_1: 2072 of 100269 rows rejected, 1495 of 54425 molecules at an intron lost, 183 of 184 introns still called
aligned_5: 4225 of 100269 rows rejected, 3061 of 54425 molecules at an intron lost, 177 of 184 introns still called
aligned_10: 11448 of 100269 rows rejected, 7143 of 54425 molecules at an intron lost, 168 of 184 introns still called
not_crossed: 3705 of 100269 rows rejected, 2502 of 54425 molecules at an intron lost, 182 of 184 introns still called
boundary_aligned: 5674 of 100269 rows rejected, 3443 of 54425 molecules at an intron lost, 178 of 184 introns still called
junction_held: 7276 of 100269 rows rejected, 4298 of 54425 molecules at an intron lost, 173 of 184 introns still called
aligned_1_and_not_crossed: 3987 of 100269 rows rejected, 2674 of 54425 molecules at an intron lost, 182 of 184 introns still called
aligned_5_and_not_crossed: 6060 of 100269 rows rejected, 4305 of 54425 molecules at an intron lost, 176 of 184 introns still called
aligned_5_and_boundary_aligned: 7020 of 100269 rows rejected, 4569 of 54425 molecules at an intron lost, 173 of 184 introns still called
aligned_5_and_junction_held: 8622 of 100269 rows rejected, 5424 of 54425 molecules at an intron lost, 168 of 184 introns still called
gapless_1: 7276 of 100269 rows rejected, 4298 of 54425 molecules at an intron lost, 173 of 184 introns still called
gapless_3: 19764 of 100269 rows rejected, 12976 of 54425 molecules at an intron lost, 168 of 184 introns still called
gapless_4: 20181 of 100269 rows rejected, 13288 of 54425 molecules at an intron lost, 164 of 184 introns still called
gapless_5: 20894 of 100269 rows rejected, 13868 of 54425 molecules at an intron lost, 162 of 184 introns still called
gapless_6: 21399 of 100269 rows rejected, 13965 of 54425 molecules at an intron lost, 160 of 184 introns still called
gapless_8: 24061 of 100269 rows rejected, 15860 of 54425 molecules at an intron lost, 160 of 184 introns still called
gapless_10: 24286 of 100269 rows rejected, 16008 of 54425 molecules at an intron lost, 158 of 184 introns still called
```

**Every line that `same_as_run_012.py` printed,** on standard output (`provenance/run-logs/D.same.out.txt`): **[ran]**

```
holds: the 11 conditions of $C/docs/dev/run-reports/012/short/aligned have the same line in short/aligned
holds: the 1018 introns of $C/docs/dev/run-reports/012/short/aligned have the same 28 columns in short/aligned
holds: the two tables of kinds are the same, byte for byte
holds: the line of gapless_1 is that of junction_held
holds: each of gapless_1, gapless_3, gapless_4, gapless_5, gapless_6, gapless_8, gapless_10 leaves no more than the one before it
holds: gapless_5 leaves no more than aligned_5_and_junction_held
holds: the breakdown has all 100269 rows and the molecules that count now, and its two classes that pass aligned_5_and_junction_held are the rows that it leaves
holds: the table of genes has the introns and the genes of all 18 conditions
holds: at each of the 1018 introns a longer stretch leaves no more molecules
holds: the table of gaps has the rows that count of its two classes, and no run ends at a clip
holds: each of the 4 listed introns has the 9 classes once, on 36 lines, and they add up to its molecules
```

and on standard error (`provenance/run-logs/D.same.txt`, which is empty): **[ran]**
