The twelve readings in the order of the draw (`windows/records.draw.tsv`, whole in the folder). "Covers" is `span`. The longest insertion is given as its length and its place: after the transcript base that many bases behind the junction, negative before it. The category is that of the draw, from run 006: **[ran]**

| Reading | Gene, junction | Record | Category in the draw | 10: covers | inserted | longest | passes | 25: covers | inserted | longest | passes | 50: covers | inserted | longest | passes | 100: covers | inserted | longest | passes |
|---:|---|---:|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | `CG12047`, 6 | 2,871,904 | `elsewhere` | yes | 0 | . | **yes** | no | 0 | . | no | no | 0 | . | no | no | 0 | . | no |
| 2 | `CG14205`, 7 | 4,608,370 | `elsewhere` | yes | 5 | 4 at 6 | **yes** | yes | 59 | 51 at -14 | no | yes | 59 | 51 at -14 | no | yes | 61 | 51 at -14 | no |
| 3 | `CG7333`, 2 | 14,920,919 | `elsewhere` | yes | 0 | . | **yes** | yes | 0 | . | **yes** | no | 0 | . | no | no | 0 | . | no |
| 4 | `CG5887`, 3 | 14,265,484 | `elsewhere` | yes | 5 | 2 at -6 | **yes** | yes | 120 | 115 at 18 | no | yes | 120 | 115 at 18 | no | yes | 127 | 115 at 18 | no |
| 5 | `CG10842`, 6 | 8,820,521 | `elsewhere` | yes | 0 | . | **yes** | yes | 57 | 48 at 18 | no | yes | 57 | 48 at 18 | no | yes | 57 | 48 at 18 | no |
| 6 | `CG2060`, 5 | 8,623,951 | `elsewhere` | yes | 1 | 1 at -6 | **yes** | yes | 54 | 53 at -10 | no | yes | 54 | 53 at -10 | no | yes | 54 | 53 at -10 | no |
| 7 | `CG33196`, 15 | 5,499,056 | `elsewhere` | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 0 | . | **yes** |
| 8 | `CG13794`, 5 | 5,918,342 | `elsewhere` | yes | 4 | 2 at 0 | **yes** | yes | 54 | 40 at 20 | no | yes | 58 | 40 at 20 | no | yes | 58 | 40 at 20 | no |
| 9 | `CG12519`, 1 | 12,697,189 | `elsewhere` | yes | 7 | 4 at 7 | **yes** | yes | 16 | 4 at 7 | no | yes | 30 | 9 at 25 | no | no | 31 | 9 at 25 | no |
| 10 | `CG13063`, 1 | 12,315,407 | `elsewhere` | yes | 0 | . | **yes** | no | 0 | . | no | no | 0 | . | no | no | 2 | 1 at 58 | no |
| 11 | `CG40196`, 2 | 7,861,881 | `parent_without_intron` | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 0 | . | **yes** |
| 12 | `CG40196`, 1 | 7,855,182 | `parent_without_intron` | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 1 | 1 at -28 | **yes** | yes | 1 | 1 at -28 | **yes** |

The transcript bases that the record covers and the read bases that are aligned to them, on the left and on the right of the junction (`covered_left`/`covered_right` and `aligned_left`/`aligned_right`): **[ran]**

| Reading | Gene, junction | Window of 10 | Window of 25 | Window of 50 | Window of 100 |
|---:|---|---|---|---|---|
| 1 | `CG12047`, 6 | 10/10 covered, 10/10 aligned | 25/23 covered, 25/23 aligned | 50/23 covered, 50/23 aligned | 100/23 covered, 100/23 aligned |
| 2 | `CG14205`, 7 | 10/10 covered, 10/8 aligned | 25/25 covered, 25/23 aligned | 50/50 covered, 50/48 aligned | 100/100 covered, 98/98 aligned |
| 3 | `CG7333`, 2 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 32/50 covered, 32/50 aligned | 32/100 covered, 32/100 aligned |
| 4 | `CG5887`, 3 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/50 aligned | 100/100 covered, 100/93 aligned |
| 5 | `CG10842`, 6 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/49 aligned | 100/100 covered, 100/98 aligned |
| 6 | `CG2060`, 5 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/50 aligned | 100/100 covered, 100/100 aligned |
| 7 | `CG33196`, 15 | 10/10 covered, 0/0 aligned | 25/25 covered, 0/0 aligned | 50/50 covered, 0/0 aligned | 100/100 covered, 0/36 aligned |
| 8 | `CG13794`, 5 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/49 aligned | 100/100 covered, 100/99 aligned |
| 9 | `CG12519`, 1 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/48 aligned | 64/100 covered, 60/96 aligned |
| 10 | `CG13063`, 1 | 10/10 covered, 10/10 aligned | 12/25 covered, 12/25 aligned | 12/50 covered, 12/50 aligned | 12/100 covered, 12/100 aligned |
| 11 | `CG40196`, 2 | 10/10 covered, 5/10 aligned | 25/25 covered, 20/25 aligned | 50/50 covered, 45/50 aligned | 100/100 covered, 95/100 aligned |
| 12 | `CG40196`, 1 | 10/10 covered, 9/5 aligned | 25/25 covered, 23/20 aligned | 50/50 covered, 48/45 aligned | 100/100 covered, 98/95 aligned |

The same by window, with the numbers of the readings: **[ran]**

| Window | Pass | Cover the window and are over the allowance | Do not cover the window |
|---|---|---|---|
| 10 | 12: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 | 0: none | 0: none |
| 25 | 4: 3, 7, 11, 12 | 6: 2, 4, 5, 6, 8, 9 | 2: 1, 10 |
| 50 | 3: 7, 11, 12 | 6: 2, 4, 5, 6, 8, 9 | 3: 1, 3, 10 |
| 100 | 3: 7, 11, 12 | 5: 2, 4, 5, 6, 8 | 4: 1, 3, 9, 10 |
