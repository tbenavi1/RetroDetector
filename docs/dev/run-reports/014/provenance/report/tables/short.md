**Nothing surprising.** Every statement that the specification says is known beforehand holds, in all three steps that have such statements. No step stopped. **[ran]**

**Two things that the specification does not name beforehand, for whoever reads the tables.** First, on the long reads, some molecules have very many rows at one junction: line 661 (`CG32580`, `draw`, `underhalf`) has 23,791 rows of 616 molecules, 344 of its molecules are `mixed`, and its 5 examples have between 6 and 75 rows at the drawn intron each; line 669 (`CG32602`, `singleton`, `joint`) has 12,561 rows of 162 molecules, 146 of its molecules are `mixed`, and its 5 examples have between 2 and 142 rows at the drawn intron each. In the examples of these introns every row is of a transcript record of its own. At the other 13 introns a molecule has under ten rows on average. So at these introns "by molecule" and "by row" are far apart, and the pattern of a molecule is mostly `mixed`. **[ran]**

Second, the ties: on the long reads, 165 of the 165 molecules of `CG2033` (targeted) that are not direct at the drawn intron are direct at both candidates; on the pairs of ISO1, 38 of the 57 molecules of `CG2033` (targeted) that are not direct at the drawn intron are direct at both candidates. The script does not break a tie, and neither does this report. **[ran]**

The three things of the draw stay apart below: the twelve of the draw, the one joint failure, and the two targeted introns. The targeted two were chosen for what was already seen of them, and say nothing about how often anything happens. **[read]** (the specification)

**1. The twelve of the draw, part L.** The molecules by class and the pattern with the most molecules (sections 7 to 9 have every pattern, the rows, the placement, and the examples): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 732 | `CG33236` | cross | 15 | 15 | 1 | 6 | 8 | 0 | 0 | `crossed`: lacks `both`, crossed by `D`, gap 84, inserted 0, flank 0 | 8 (53.3%) |
| 184 | `CG12819` | cross | 155 | 155 | 0 | 0 | 155 | 0 | 0 | `crossed`: lacks `both`, crossed by `D`, gap 313, inserted 0, flank 0 | 155 (100.0%) |
| 1345 | `CG8799` | cross | 58 | 58 | 0 | 0 | 58 | 0 | 0 | `crossed`: lacks `both`, crossed by `D`, gap 471, inserted 0, flank 0 | 58 (100.0%) |
| 842 | `CG40196` | boundary | 376 | 376 | 0 | 374 | 2 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 5, inserted 0, flank 5+ | 373 (99.2%) |
| 848 | `CG4021` | boundary | 107 | 107 | 0 | 107 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 3, inserted 0, flank 5+ | 107 (100.0%) |
| 603 | `CG31668` | boundary | 148 | 148 | 1 | 147 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 1, inserted 0, flank 5+ | 145 (98.0%) |
| 648 | `CG32506` | flank | 190 | 190 | 0 | 0 | 0 | 190 | 0 | `other`: lacks `none`, crossed by `.`, gap 0, inserted 0, flank 4 | 189 (99.5%) |
| 693 | `CG32744` | flank | 184 | 173 | 0 | 0 | 4 | 169 | 11 | `other`: lacks `none`, crossed by `.`, gap 0, inserted 0, flank 3 | 168 (91.3%) |
| 159 | `CG12359` | flank | 179 | 179 | 0 | 0 | 167 | 12 | 0 | `crossed`: lacks `both`, crossed by `D`, gap 201, inserted 0, flank 0 | 158 (88.3%) |
| 661 | `CG32580` | underhalf | 616 | 616 | 265 | 0 | 351 | 0 | 0 | `mixed` | 216 (35.1%) |
| 335 | `CG1651` | underhalf | 492 | 492 | 224 | 0 | 155 | 113 | 0 | `direct`: lacks `none`, crossed by `.`, gap 0, inserted 0, flank 5+ | 224 (45.5%) |
| 148 | `CG12101` | underhalf | 335 | 335 | 139 | 196 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 1, inserted 0, flank 5+ | 194 (57.9%) |

None of the twelve has another qualifying site with rows in these tables, so question 2 has no answer for them. **[ran]**

**2. The one joint failure, part L.** The molecules by class and the pattern with the most molecules (sections 7 to 9 have every pattern, the rows, the placement, and the examples): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 669 | `CG32602` | joint | 162 | 162 | 4 | 1 | 151 | 6 | 0 | `mixed` | 146 (90.1%) |

Of its 162 molecules, 21 have five aligned bases on each side on a row, 157 both boundary bases on a row, and 17 each on another row and both on none. It has no other site. **[ran]**

**3. The two targeted introns, part L.** The molecules by class and the pattern with the most molecules (sections 7 to 9 have every pattern, the rows, the placement, and the examples): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 480 | `CG2033` | boundary | 166 | 166 | 1 | 164 | 1 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 4, inserted 0, flank 5+ | 164 (98.8%) |
| 533 | `CG3019` | boundary | 142 | 142 | 0 | 142 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 1, inserted 0, flank 5+ | 142 (100.0%) |

`CG2033`: of the 165 molecules that are not direct at the drawn intron, 165 also meet the direct criterion at a candidate, 165 at a candidate without an inserted base, and 165 at more than one candidate (a tie, which is not broken). **[ran]**

`CG3019`: of the 142 molecules that are not direct at the drawn intron, 77 also meet the direct criterion at a candidate, 77 at a candidate without an inserted base, and 0 at more than one candidate. **[ran]**

**4. Step C, the three introns that are also lost on the pairs of ISO1** (one of the draw and the two targeted ones; the rows of run 010): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 842 | `CG40196` | boundary | 120 | 120 | 0 | 120 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 5, inserted 0, flank 5+ | 120 (100.0%) |
| 480 | `CG2033` | boundary | 58 | 58 | 1 | 57 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 4, inserted 0, flank 5+ | 57 (98.3%) |
| 533 | `CG3019` | boundary | 46 | 46 | 0 | 46 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 1, inserted 0, flank 5+ | 46 (100.0%) |

All three have the same pattern with the most molecules on the pairs as on the long reads, each within its sample. **[ran]**

`CG2033` on the pairs: of the 57 pairs that are not direct at the drawn intron, 57 also meet the direct criterion at a candidate, 57 at a candidate without an inserted base, and 38 at more than one candidate (a tie, which is not broken). **[ran]**

`CG3019` on the pairs: of the 46 pairs that are not direct at the drawn intron, 44 also meet the direct criterion at a candidate, 44 at a candidate without an inserted base, and 0 at more than one candidate. **[ran]**

Of the rows that run 013 changed, 0 are at one of these three introns. **[ran]**

**5. Step D, apart from all three: the joint intron on the pairs of ISO1** (the rows of run 010): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 669 | `CG32602` | joint | 599 | 585 | 0 | 0 | 426 | 159 | 14 | `crossed`: lacks `both`, crossed by `D`, gap 21, inserted 0, flank 0 | 424 (70.8%) |

Of its 599 pairs, 0 have five aligned bases on each side on a row, 161 both boundary bases on a row, and 0 each on another row and both on none. 13 of the rows that run 013 changed are at it, of 13 molecules. **[ran]**

This run measures no accuracy and decides nothing. A molecule that also meets the direct criterion at a candidate has a record that meets it at that other annotated junction, and that says nothing about where the molecule came from. **[read]** (the specification)
