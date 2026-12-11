**1. How many supporting records still pass, and what stops the others.** Of the 673,272 rows of the window of 10, 569,358 pass with a window of 25 (84.6%), 547,337 with 50 (81.3%), and 521,123 with 100 (77.4%). As records, 438,797, 423,699, and 410,692 of 532,079. **Too little of the record on one side stops more rows than inserted bases do, at every window:** 80,971 rows do not cover the window of 25 and 22,943 cover it and are over the allowance; at 50 they are 92,174 and 33,761; at 100, 108,056 and 44,093. Of the rows over the allowance, 14,238, 19,049, and 24,268 have a single insertion of 20 bases or more, and at a window of 50 15,795 of those 19,049 lie 10 to 29 bases from the junction (section 6). **[ran]**

The molecules fall much more than the rows: 60,986 supporting molecules with the window of 10, 24,783 with 25, 20,317 with 50, and 17,471 with 100. Before the genome stage, 1,501 junctions meet the minimum with the window of 10, and 651, 552, and 455 with the wider windows (section 5). **[ran]**

**2. Which of the 1,501 junctions keep their call.** After the genome stage with a probe of 50, the window of 10 calls 767 junctions, as run 006 did, and the package's rule calls 621 with a window of 25, 549 with 50, and 455 with 100. "Span alone" calls 711, 677, and 622. By class, for the windows of 10, 25, 50, and 100 with the package's rule: **[ran]**

- Reads align elsewhere (574 junctions): 574, 494, 440, 365. With span alone at 25, 50, and 100: 540, 508, 465. **[ran]**
- Reads mostly hold the intron, kept by run 006 (133 junctions): 133, 75, 61, 50. With span alone at 25, 50, and 100: 111, 109, 107. **[ran]**
- Reads mostly hold the intron, dropped by run 006 (734 junctions): 0, 0, 0, 0. With span alone at 25, 50, and 100: 0, 0, 0. **[ran]**
- Reads lack the intron at the gene (45 junctions): 45, 45, 43, 35. With span alone at 25, 50, and 100: 45, 45, 37. **[ran]**
- Conflicting (10 junctions): 10, 2, 2, 2. With span alone at 25, 50, and 100: 10, 10, 10. **[ran]**
- No majority (4 junctions): 4, 4, 2, 2. With span alone at 25, 50, and 100: 4, 4, 2. **[ran]**
- Unclear (1 junction): 1, 1, 1, 1. With span alone at 25, 50, and 100: 1, 1, 1. **[ran]**

So the junctions whose reads lack the intron at the gene keep their call up to a window of 50 but for two (45, 45, 43, then 35 at 100), the 734 that run 006 dropped stay dropped, and the largest losses are among the junctions whose reads align elsewhere and those whose reads mostly hold the intron and which run 006 kept. Neither class is truth, and a junction that loses its call is not thereby shown to be wrong (section 8). **[ran]**

**3. The window of 10 beside the panel of Bai et al.: the published result, exactly.** All 16 checks of `same_panel_result.py` hold. 16 of 65 verified entries have the parent detected, and 41 of 146 of their junctions are called, as expected. The summary has 52 called junctions of 185, as published. **No wider window was scored on the panel, and I looked into no entry of it** (section 9). **[ran]**

**4. The twelve readings of the draw.** All twelve pass with the window of 10. 4 pass with 25, 3 with 50, and 3 with 100. **The prediction for the window of 50 holds in its counts:** 6 records cover the window and are over the allowance (readings 2, 4, 5, 6, 8, 9), 3 do not cover it (readings 1, 3, 10), and 3 pass (readings 7, 11, 12). I do not have the prediction record by record, so I can only set the counts beside it (section 10). **[ran]**
