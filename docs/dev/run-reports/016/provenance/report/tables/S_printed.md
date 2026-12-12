The comparison printed, on standard error (`provenance/run-logs/B.compare.txt`): **[ran]**

```
as_now: 0 of 100269 rows rejected, 0 of 54447 molecules at an intron lost, 184 of 184 introns still called
aligned_1: 2072 of 100269 rows rejected, 1517 of 54447 molecules at an intron lost, 183 of 184 introns still called
aligned_5: 4225 of 100269 rows rejected, 3083 of 54447 molecules at an intron lost, 177 of 184 introns still called
aligned_10: 11448 of 100269 rows rejected, 7165 of 54447 molecules at an intron lost, 168 of 184 introns still called
not_crossed: 3705 of 100269 rows rejected, 2523 of 54447 molecules at an intron lost, 182 of 184 introns still called
boundary_aligned: 5674 of 100269 rows rejected, 3465 of 54447 molecules at an intron lost, 178 of 184 introns still called
junction_held: 7276 of 100269 rows rejected, 4320 of 54447 molecules at an intron lost, 173 of 184 introns still called
aligned_1_and_not_crossed: 3987 of 100269 rows rejected, 2695 of 54447 molecules at an intron lost, 182 of 184 introns still called
aligned_5_and_not_crossed: 6060 of 100269 rows rejected, 4327 of 54447 molecules at an intron lost, 176 of 184 introns still called
aligned_5_and_boundary_aligned: 7020 of 100269 rows rejected, 4591 of 54447 molecules at an intron lost, 173 of 184 introns still called
aligned_5_and_junction_held: 8622 of 100269 rows rejected, 5446 of 54447 molecules at an intron lost, 168 of 184 introns still called
gapless_1: 7276 of 100269 rows rejected, 4320 of 54447 molecules at an intron lost, 173 of 184 introns still called
gapless_3: 19764 of 100269 rows rejected, 12998 of 54447 molecules at an intron lost, 168 of 184 introns still called
gapless_4: 20181 of 100269 rows rejected, 13310 of 54447 molecules at an intron lost, 164 of 184 introns still called
gapless_5: 20894 of 100269 rows rejected, 13890 of 54447 molecules at an intron lost, 162 of 184 introns still called
gapless_6: 21399 of 100269 rows rejected, 13987 of 54447 molecules at an intron lost, 160 of 184 introns still called
gapless_8: 24061 of 100269 rows rejected, 15882 of 54447 molecules at an intron lost, 160 of 184 introns still called
gapless_10: 24286 of 100269 rows rejected, 16030 of 54447 molecules at an intron lost, 158 of 184 introns still called
```

**Every line that `lost_adds_up.py` printed,** on standard output (`provenance/run-logs/B.adds_up.out.txt`): **[ran]**

```
holds: the 9 tables of $C/docs/dev/run-reports/015/short/aligned.run013 are those of short/aligned.run013, byte for byte
holds: the table of lost molecules has the 3 pairs of rules of the run
holds: for each pair, no intron has more molecules under the second rule, and the lines are the introns called under the first, each once
holds: on each of the 519 lines the support, the loss, and the calls add up
holds: the 147 lines of breaks are those of the 52 lines with lost molecules, and no run ends at a clip
counted: gapless_1:gapless_3: 173 introns, 5 lose the call, 8616 molecules lost, 469 at introns that lose the call and 8147 at introns that keep it
counted: gapless_1:gapless_3, the 5 introns that lose the call: 4 90_or_more, 1 50_to_90, 0 under_50, 0 no_loss
counted: gapless_1:gapless_3, the 168 introns that keep the call: 5 90_or_more, 3 50_to_90 (1 tied), 2 under_50, 158 no_loss
counted: gapless_1:gapless_5: 173 introns, 11 lose the call, 9477 molecules lost, 9225 at introns that lose the call and 252 at introns that keep it
counted: gapless_1:gapless_5, the 11 introns that lose the call: 8 90_or_more, 2 50_to_90, 1 under_50, 0 no_loss
counted: gapless_1:gapless_5, the 162 introns that keep the call: 5 90_or_more, 1 50_to_90, 1 under_50, 155 no_loss
counted: aligned_5_and_boundary_aligned:gapless_5: 173 introns, 11 lose the call, 9208 molecules lost, 8983 at introns that lose the call and 225 at introns that keep it
counted: aligned_5_and_boundary_aligned:gapless_5, the 11 introns that lose the call: 9 90_or_more, 2 50_to_90, 0 under_50, 0 no_loss
counted: aligned_5_and_boundary_aligned:gapless_5, the 162 introns that keep the call: 6 90_or_more, 2 50_to_90, 0 under_50, 154 no_loss
example: gapless_1:gapless_3, most molecules lost: Dmel_CG44666 NT_033778.4 20780707 20780808: 314 of 314 lost, 275 with the top break (0.8758), which is left D 9 1, tied 1
example: gapless_1:gapless_3, most molecules lost: Dmel_CG1651 NC_004353.4 115203 115257: 75 of 75 lost, 75 with the top break (1.0000), which is left I 9 1, tied 1
example: gapless_1:gapless_3, most molecules lost: Dmel_CR33940 NT_037436.4 19487250 19487674: 34 of 34 lost, 33 with the top break (0.9706), which is right D 7 1, tied 1
example: gapless_1:gapless_3, most molecules lost: Dmel_CG32767 NC_004354.4 5078027 5078120: 26 of 27 lost, 26 with the top break (1.0000), which is left I 3 1, tied 1
example: gapless_1:gapless_3, most molecules lost: Dmel_CG31072 NT_033777.3 26843917 26846941: 20 of 20 lost, 20 with the top break (1.0000), which is left D 1 2, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CR45851 NW_007931121.1 36404 37482: 7340 of 7340 lost, 7267 with the top break (0.9901), which is left I 3 1, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CG32580 NC_004354.4 16019348 16019639: 553 of 559 lost, 550 with the top break (0.9946), which is left D 18 4, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CG32602 NC_004354.4 14281416 14281530: 466 of 472 lost, 424 with the top break (0.9099), which is left I 1 2, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CG44666 NT_033778.4 20780707 20780808: 314 of 314 lost, 275 with the top break (0.8758), which is left D 9 1, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CR32865 NT_033777.3 12475690 12477264: 206 of 215 lost, 160 with the top break (0.7767), which is left D 4 1, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CG32602 NC_004354.4 14283932 14284004: 29 of 34 lost, 14 with the top break (0.4828), which is left D 6 4, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CG32767 NC_004354.4 5078027 5078120: 27 of 27 lost, 26 with the top break (0.9630), which is left I 3 1, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CR33940 NT_037436.4 19487250 19487674: 34 of 34 lost, 33 with the top break (0.9706), which is right D 7 1, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CG32602 NC_004354.4 14282191 14282248: 161 of 161 lost, 160 with the top break (0.9938), which is left D 21 3, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CG1651 NC_004353.4 115203 115257: 75 of 75 lost, 75 with the top break (1.0000), which is left I 9 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CR45851 NW_007931121.1 36404 37482: 7348 of 7348 lost, 7267 with the top break (0.9890), which is left I 3 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CG32602 NC_004354.4 14281416 14281530: 877 of 883 lost, 553 with the top break (0.6306), which is junction I 1 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CR46483 NT_037436.4 24965097 24972537: 249 of 249 lost, 249 with the top break (1.0000), which is junction I 1 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CR32865 NT_033777.3 12475690 12477264: 206 of 215 lost, 160 with the top break (0.7767), which is left D 4 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CG1651 NC_004353.4 115203 115257: 75 of 75 lost, 75 with the top break (1.0000), which is left I 9 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG32767 NC_004354.4 5078027 5078120: 27 of 27 lost, 26 with the top break (0.9630), which is left I 3 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG2033 NC_004354.4 13337540 13337610: 38 of 38 lost, 37 with the top break (0.9737), which is junction I 4 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG3265 NT_033778.4 6754439 6754704: 44 of 44 lost, 43 with the top break (0.9773), which is junction I 3 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG33170 NT_037436.4 22866035 22867115: 54 of 54 lost, 53 with the top break (0.9815), which is junction I 1 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG31072 NT_033777.3 26843917 26846941: 20 of 20 lost, 20 with the top break (1.0000), which is left D 1 2, tied 1
```

and on standard error (`provenance/run-logs/B.adds_up.txt`, which is empty): **[ran]**
