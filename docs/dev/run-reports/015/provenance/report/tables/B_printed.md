The comparison printed, on standard error (`provenance/run-logs/B.compare.txt`): **[ran]**

```
as_now: 0 of 673272 rows rejected, 0 of 62217 molecules at an intron lost, 351 of 351 introns still called
aligned_1: 235448 of 673272 rows rejected, 3594 of 62217 molecules at an intron lost, 330 of 351 introns still called
aligned_5: 387306 of 673272 rows rejected, 6972 of 62217 molecules at an intron lost, 317 of 351 introns still called
aligned_10: 496404 of 673272 rows rejected, 20578 of 62217 molecules at an intron lost, 253 of 351 introns still called
not_crossed: 265371 of 673272 rows rejected, 4404 of 62217 molecules at an intron lost, 329 of 351 introns still called
boundary_aligned: 298074 of 673272 rows rejected, 7885 of 62217 molecules at an intron lost, 317 of 351 introns still called
junction_held: 320600 of 673272 rows rejected, 9434 of 62217 molecules at an intron lost, 307 of 351 introns still called
aligned_1_and_not_crossed: 276268 of 673272 rows rejected, 5102 of 62217 molecules at an intron lost, 326 of 351 introns still called
aligned_5_and_not_crossed: 417516 of 673272 rows rejected, 7666 of 62217 molecules at an intron lost, 316 of 351 introns still called
aligned_5_and_boundary_aligned: 430070 of 673272 rows rejected, 10073 of 62217 molecules at an intron lost, 308 of 351 introns still called
aligned_5_and_junction_held: 452490 of 673272 rows rejected, 11584 of 62217 molecules at an intron lost, 299 of 351 introns still called
gapless_1: 320600 of 673272 rows rejected, 9434 of 62217 molecules at an intron lost, 307 of 351 introns still called
gapless_3: 396550 of 673272 rows rejected, 18938 of 62217 molecules at an intron lost, 229 of 351 introns still called
gapless_4: 468058 of 673272 rows rejected, 22362 of 62217 molecules at an intron lost, 214 of 351 introns still called
gapless_5: 540488 of 673272 rows rejected, 24425 of 62217 molecules at an intron lost, 207 of 351 introns still called
gapless_6: 549871 of 673272 rows rejected, 25614 of 62217 molecules at an intron lost, 200 of 351 introns still called
gapless_8: 573779 of 673272 rows rejected, 27741 of 62217 molecules at an intron lost, 185 of 351 introns still called
gapless_10: 579101 of 673272 rows rejected, 29406 of 62217 molecules at an intron lost, 177 of 351 introns still called
```

**Every line that `same_as_run_012.py` printed,** on standard output (`provenance/run-logs/B.same.out.txt`): **[ran]**

```
holds: the 11 conditions of $C/docs/dev/run-reports/012/long/aligned have the same line in long/aligned
holds: the 1413 introns of $C/docs/dev/run-reports/012/long/aligned have the same 28 columns in long/aligned
holds: the two tables of kinds are the same, byte for byte
holds: the line of gapless_1 is that of junction_held
holds: each of gapless_1, gapless_3, gapless_4, gapless_5, gapless_6, gapless_8, gapless_10 leaves no more than the one before it
holds: gapless_5 leaves no more than aligned_5_and_junction_held
holds: the breakdown has all 673272 rows and the molecules that count now, and its two classes that pass aligned_5_and_junction_held are the rows that it leaves
holds: the table of genes has the introns and the genes of all 18 conditions
holds: at each of the 1413 introns a longer stretch leaves no more molecules
holds: the table of gaps has the rows that count of its two classes, and no run ends at a clip
holds: each of the 15 listed introns has the 9 classes once, on 135 lines, and they add up to its molecules
```

and on standard error (`provenance/run-logs/B.same.txt`, which is empty): **[ran]**
