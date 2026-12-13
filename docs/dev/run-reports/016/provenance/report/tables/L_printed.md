The comparison printed, on standard error (`provenance/run-logs/A.compare.txt`): **[ran]**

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

**Every line that `lost_adds_up.py` printed,** on standard output (`provenance/run-logs/A.adds_up.out.txt`): **[ran]**

```
holds: the 9 tables of $C/docs/dev/run-reports/015/long/aligned are those of long/aligned, byte for byte
holds: the table of lost molecules has the 3 pairs of rules of the run
holds: for each pair, no intron has more molecules under the second rule, and the lines are the introns called under the first, each once
holds: on each of the 922 lines the support, the loss, and the calls add up
holds: the 2051 lines of breaks are those of the 725 lines with lost molecules, and no run ends at a clip
counted: gapless_1:gapless_3: 307 introns, 78 lose the call, 9301 molecules lost, 8002 at introns that lose the call and 1299 at introns that keep it
counted: gapless_1:gapless_3, the 78 introns that lose the call: 65 90_or_more, 8 50_to_90, 5 under_50, 0 no_loss
counted: gapless_1:gapless_3, the 229 introns that keep the call: 68 90_or_more (1 tied), 52 50_to_90 (15 tied), 6 under_50 (5 tied), 103 no_loss
counted: gapless_1:gapless_5: 307 introns, 100 lose the call, 14695 molecules lost, 11162 at introns that lose the call and 3533 at introns that keep it
counted: gapless_1:gapless_5, the 100 introns that lose the call: 84 90_or_more, 11 50_to_90 (1 tied), 5 under_50, 0 no_loss
counted: gapless_1:gapless_5, the 207 introns that keep the call: 68 90_or_more (1 tied), 68 50_to_90 (19 tied), 22 under_50 (11 tied), 49 no_loss
counted: aligned_5_and_boundary_aligned:gapless_5: 308 introns, 101 lose the call, 14028 molecules lost, 11281 at introns that lose the call and 2747 at introns that keep it
counted: aligned_5_and_boundary_aligned:gapless_5, the 101 introns that lose the call: 86 90_or_more (1 tied), 8 50_to_90 (1 tied), 7 under_50 (2 tied), 0 no_loss
counted: aligned_5_and_boundary_aligned:gapless_5, the 207 introns that keep the call: 64 90_or_more (2 tied), 73 50_to_90 (21 tied), 25 under_50 (10 tied), 45 no_loss
example: gapless_1:gapless_3, most molecules lost: CG4118 NT_037436.4 16577313 16577382: 450 of 458 lost, 449 with the top break (0.9978), which is right I 1 1, tied 1
example: gapless_1:gapless_3, most molecules lost: CG1651 NC_004353.4 115203 115257: 337 of 337 lost, 208 with the top break (0.6172), which is left I 4 1, tied 1
example: gapless_1:gapless_3, most molecules lost: CG1455 NT_033777.3 31043471 31043717: 233 of 235 lost, 231 with the top break (0.9914), which is left D 3 1, tied 1
example: gapless_1:gapless_3, most molecules lost: CG8331 NT_033778.4 14170723 14172289: 221 of 229 lost, 221 with the top break (1.0000), which is right I 1 2, tied 1
example: gapless_1:gapless_3, most molecules lost: CG13325 NT_033778.4 13124929 13124986: 220 of 224 lost, 217 with the top break (0.9864), which is right D 1 2, tied 1
example: gapless_1:gapless_3, lowest share: CG18000 NC_004354.4 20229073 20229139: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_3, lowest share: CG32823 NC_004354.4 20190416 20190482: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_3, lowest share: CG33497 NC_004354.4 20182692 20182758: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_3, lowest share: CG46275 NC_004354.4 20198132 20198198: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_3, lowest share: CG46276 NC_004354.4 20205856 20205922: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_5, most molecules lost: CG32708 NC_004354.4 9086319 9086396: 823 of 824 lost, 661 with the top break (0.8032), which is left I 4 3, tied 1
example: gapless_1:gapless_5, most molecules lost: CG4118 NT_037436.4 16577313 16577382: 451 of 458 lost, 449 with the top break (0.9956), which is right I 1 1, tied 1
example: gapless_1:gapless_5, most molecules lost: CG1651 NC_004353.4 115203 115257: 337 of 337 lost, 215 with the top break (0.6380), which is right I 5 3, tied 1
example: gapless_1:gapless_5, most molecules lost: CG1455 NT_033777.3 31043471 31043717: 233 of 235 lost, 232 with the top break (0.9957), which is right D 4 3, tied 1
example: gapless_1:gapless_5, most molecules lost: CG2999 NC_004353.4 906998 907073: 221 of 222 lost, 114 with the top break (0.5158), which is right I 8 4, tied 1
example: gapless_1:gapless_5, lowest share: CG18000 NC_004354.4 20229073 20229139: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: gapless_1:gapless_5, lowest share: CG32823 NC_004354.4 20190416 20190482: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: gapless_1:gapless_5, lowest share: CG33497 NC_004354.4 20182692 20182758: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: gapless_1:gapless_5, lowest share: CG46275 NC_004354.4 20198132 20198198: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: gapless_1:gapless_5, lowest share: CG46276 NC_004354.4 20205856 20205922: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG32708 NC_004354.4 9086319 9086396: 823 of 824 lost, 661 with the top break (0.8032), which is left I 4 3, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG4118 NT_037436.4 16577313 16577382: 451 of 458 lost, 449 with the top break (0.9956), which is right I 1 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG1651 NC_004353.4 115203 115257: 224 of 224 lost, 215 with the top break (0.9598), which is right I 5 3, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG8331 NT_033778.4 14170723 14172289: 222 of 230 lost, 221 with the top break (0.9955), which is right I 1 2, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG2999 NC_004353.4 906998 907073: 221 of 222 lost, 114 with the top break (0.5158), which is right I 8 4, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG32602 NC_004354.4 14283932 14284004: 10 of 10 lost, 4 with the top break (0.4000), which is left D 3 4, tied 2
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG9463 NT_033779.5 8766597 8766659: 10 of 10 lost, 4 with the top break (0.4000), which is left D 2 2, tied 3
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG18000 NC_004354.4 20229073 20229139: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG32823 NC_004354.4 20190416 20190482: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG33497 NC_004354.4 20182692 20182758: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
```

and on standard error (`provenance/run-logs/A.adds_up.txt`, which is empty): **[ran]**
