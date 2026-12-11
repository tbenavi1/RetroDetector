`readings/places.summary.json` has 179,649 readings of 53,748 read names, at 627 introns of 462 genes. `rows_not_in_the_annotation` is 0 and `rows_with_another_gene_in_the_annotation` is 0. **Every reading joins the annotation,** so no group has a reading without the join, and every share below is of all readings of its line. A group of the summary is `reading/examined/class_in_run_003/majority_in_run_003/still_called`. **[ran]**

The readings by kind and by whether every read of the junction was examined, from the summary of the places and from `readings/check.json`: **[ran]**

| Kind of reading | Junction | Readings in `places.summary.json` | Readings in `check.json` |
|---|---|---:|---:|
| `same` | `all_examined` | 119,331 | 119,331 |
| `same` | `capped` | 43,222 | 43,222 |
| `opposed` | `all_examined` | 9,773 | 9,773 |
| `opposed` | `capped` | 1,536 | 1,536 |
| `other` | `all_examined` | 5,145 | 5,145 |
| `other` | `capped` | 642 | 642 |

### `all_examined`: every read of the junction was examined in run 003

Where the readings lie, by distance. One line for a kind of reading, the class of the read in run 003, and the category of run 006. The distance is the smaller distance of the two bases from the intron, in bases, on the contig of the gene. A reading on another contig or without a place has no distance: **[ran]**

| Kind | Class in run 003 | Category in run 006 | Readings | In the intron | Up to 100 | Up to 1,000 | Up to 10,000 | Up to 100,000 | Farther | Other contig | Share on another contig | No place | Not in the annotation |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 55,924 | 55,897 | 27 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `same` | `intron_deleted` | `parent_without_intron` | 1,624 | 0 | 1,624 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `same` | `mapped_elsewhere` | `elsewhere` | 61,783 | 0 | 0 | 17 | 2,422 | 3,447 | 9,992 | 45,905 | 74.3% | 0 | 0 |
| `opposed` | `intron_present` | `elsewhere` | 9,773 | 0 | 44 | 1,101 | 6,754 | 1,874 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_present` | `unclear` | 682 | 573 | 6 | 16 | 25 | 62 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_present` | `not_aligned` | 1,064 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 1,064 | 0 |
| `other` | `intron_deleted` | `elsewhere` | 1,009 | 0 | 6 | 133 | 870 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_deleted` | `unclear` | 340 | 0 | 336 | 4 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `parent_without_intron` | 11 | 0 | 11 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `unclear` | 376 | 0 | 27 | 0 | 62 | 165 | 0 | 122 | 32.4% | 0 | 0 |
| `other` | `mapped_elsewhere` | `not_aligned` | 388 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 388 | 0 |
| `other` | `conflicting` | `parent_with_intron` | 361 | 361 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `conflicting` | `elsewhere` | 370 | 0 | 83 | 49 | 139 | 99 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `conflicting` | `unclear` | 209 | 1 | 132 | 0 | 21 | 55 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `parent_without_intron` | 136 | 0 | 136 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `elsewhere` | 18 | 0 | 0 | 0 | 14 | 4 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `unclear` | 85 | 0 | 85 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `not_aligned` | 94 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 94 | 0 |
| `other` | `no_genome_alignment` | `not_aligned` | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 2 | 0 |

The same readings by pattern, which is the places of the two bases: **[ran]**

| Kind | Class in run 003 | Category in run 006 | `between_genes+between_genes` | `other_exon+other_exon` | `other_exon+other_nonexon` | `other_nonexon+other_nonexon` | `parent_exon+other_exon` | `parent_exon+parent_exon` | `parent_exon+parent_nonexon` | `parent_nonexon+other_nonexon` | `parent_nonexon+parent_nonexon` | `no_place` | `other_contig` | All |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | . | . | . | . | 1,218 | 3,361 | 51,118 | 159 | 68 | . | . | 55,924 |
| `same` | `intron_deleted` | `parent_without_intron` | . | . | . | . | . | 1,434 | 190 | . | . | . | . | 1,624 |
| `same` | `mapped_elsewhere` | `elsewhere` | 765 | 10,644 | 3,139 | 905 | . | 397 | 28 | . | . | . | 45,905 | 61,783 |
| `opposed` | `intron_present` | `elsewhere` | 224 | 2,718 | 4,474 | . | . | 2,258 | 99 | . | . | . | . | 9,773 |
| `other` | `intron_present` | `unclear` | . | 75 | . | . | . | 45 | 561 | . | 1 | . | . | 682 |
| `other` | `intron_present` | `not_aligned` | . | . | . | . | . | . | . | . | . | 1,064 | . | 1,064 |
| `other` | `intron_deleted` | `elsewhere` | . | . | . | . | . | 1,003 | 6 | . | . | . | . | 1,009 |
| `other` | `intron_deleted` | `unclear` | . | . | . | . | . | 340 | . | . | . | . | . | 340 |
| `other` | `mapped_elsewhere` | `parent_without_intron` | . | . | . | . | . | 11 | . | . | . | . | . | 11 |
| `other` | `mapped_elsewhere` | `unclear` | . | 185 | . | . | . | 69 | . | . | . | . | 122 | 376 |
| `other` | `mapped_elsewhere` | `not_aligned` | . | . | . | . | . | . | . | . | . | 388 | . | 388 |
| `other` | `conflicting` | `parent_with_intron` | . | . | . | . | . | . | 361 | . | . | . | . | 361 |
| `other` | `conflicting` | `elsewhere` | . | 76 | 55 | . | . | 238 | 1 | . | . | . | . | 370 |
| `other` | `conflicting` | `unclear` | . | 76 | . | . | . | 133 | . | . | . | . | . | 209 |
| `other` | `unclear` | `parent_without_intron` | . | . | . | . | . | 128 | 8 | . | . | . | . | 136 |
| `other` | `unclear` | `elsewhere` | 3 | 5 | 5 | . | . | 5 | . | . | . | . | . | 18 |
| `other` | `unclear` | `unclear` | . | . | . | . | . | 85 | . | . | . | . | . | 85 |
| `other` | `unclear` | `not_aligned` | . | . | . | . | . | . | . | . | . | 94 | . | 94 |
| `other` | `no_genome_alignment` | `not_aligned` | . | . | . | . | . | . | . | . | . | 2 | . | 2 |

Of those with an exon of another gene: the readings with an exon and an annotated intron of one other gene, by the length of that intron (`rows_with_an_exon_and_an_intron_of_one_other_gene_by_category_and_intron_length`): **[ran]**

| Kind | Class in run 003 | Category in run 006 | Intron up to 150 bases | Up to 1,000 | Longer | All |
|---|---|---|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 242 | 1,641 | 3,862 | 5,745 |
| `same` | `mapped_elsewhere` | `elsewhere` | 2,959 | 103 | 151 | 3,213 |
| `opposed` | `intron_present` | `elsewhere` | 4,017 | 424 | 151 | 4,592 |
| `other` | `intron_present` | `unclear` | 0 | 11 | 0 | 11 |
| `other` | `intron_deleted` | `elsewhere` | 0 | 77 | 0 | 77 |
| `other` | `conflicting` | `elsewhere` | 55 | 90 | 0 | 145 |
| `other` | `conflicting` | `unclear` | 0 | 1 | 0 | 1 |
| `other` | `unclear` | `elsewhere` | 5 | 0 | 0 | 5 |

And the readings with exons of one other gene at both bases, by whether an annotated intron of that gene lies between the bases (`rows_with_exons_of_one_other_gene_by_category_and_its_introns_between`): **[ran]**

| Kind | Class in run 003 | Category in run 006 | No intron between | One or more | All |
|---|---|---|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 935 | 678 | 1,613 |
| `same` | `intron_deleted` | `parent_without_intron` | 0 | 64 | 64 |
| `same` | `mapped_elsewhere` | `elsewhere` | 10,565 | 85 | 10,650 |
| `opposed` | `intron_present` | `elsewhere` | 2,586 | 160 | 2,746 |
| `other` | `intron_present` | `unclear` | 11 | 75 | 86 |
| `other` | `intron_deleted` | `elsewhere` | 79 | 0 | 79 |
| `other` | `mapped_elsewhere` | `unclear` | 0 | 185 | 185 |
| `other` | `conflicting` | `elsewhere` | 168 | 0 | 168 |
| `other` | `conflicting` | `unclear` | 1 | 76 | 77 |
| `other` | `unclear` | `elsewhere` | 5 | 0 | 5 |

### `capped`: run 003 examined 200 of the reads of the junction

Where the readings lie, by distance. One line for a kind of reading, the class of the read in run 003, and the category of run 006. The distance is the smaller distance of the two bases from the intron, in bases, on the contig of the gene. A reading on another contig or without a place has no distance: **[ran]**

| Kind | Class in run 003 | Category in run 006 | Readings | In the intron | Up to 100 | Up to 1,000 | Up to 10,000 | Up to 100,000 | Farther | Other contig | Share on another contig | No place | Not in the annotation |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 16,457 | 16,457 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `same` | `intron_deleted` | `parent_without_intron` | 757 | 0 | 757 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `same` | `mapped_elsewhere` | `elsewhere` | 26,008 | 0 | 0 | 2 | 309 | 1,071 | 2,822 | 21,804 | 83.8% | 0 | 0 |
| `opposed` | `intron_present` | `parent_without_intron` | 72 | 0 | 72 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `opposed` | `intron_present` | `elsewhere` | 1,464 | 0 | 33 | 84 | 1,035 | 312 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_present` | `unclear` | 7 | 0 | 0 | 0 | 0 | 7 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_present` | `not_aligned` | 70 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 70 | 0 |
| `other` | `intron_deleted` | `elsewhere` | 92 | 0 | 2 | 8 | 72 | 10 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `parent_without_intron` | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `unclear` | 18 | 0 | 0 | 0 | 0 | 18 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `not_aligned` | 180 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 180 | 0 |
| `other` | `conflicting` | `parent_with_intron` | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `conflicting` | `parent_without_intron` | 44 | 0 | 44 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `conflicting` | `elsewhere` | 130 | 0 | 12 | 16 | 98 | 4 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `parent_without_intron` | 26 | 0 | 26 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `unclear` | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `not_aligned` | 72 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 72 | 0 |

The same readings by pattern, which is the places of the two bases: **[ran]**

| Kind | Class in run 003 | Category in run 006 | `other_exon+other_exon` | `other_exon+other_nonexon` | `other_nonexon+other_nonexon` | `parent_exon+parent_exon` | `parent_exon+parent_nonexon` | `parent_nonexon+parent_nonexon` | `no_place` | `other_contig` | All |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | . | . | . | 1,001 | 15,455 | 1 | . | . | 16,457 |
| `same` | `intron_deleted` | `parent_without_intron` | . | . | . | 757 | . | . | . | . | 757 |
| `same` | `mapped_elsewhere` | `elsewhere` | 2,352 | 852 | 9 | 787 | 107 | 97 | . | 21,804 | 26,008 |
| `opposed` | `intron_present` | `parent_without_intron` | . | . | . | 72 | . | . | . | . | 72 |
| `opposed` | `intron_present` | `elsewhere` | 385 | 228 | . | 661 | 125 | 65 | . | . | 1,464 |
| `other` | `intron_present` | `unclear` | . | . | . | . | . | 7 | . | . | 7 |
| `other` | `intron_present` | `not_aligned` | . | . | . | . | . | . | 70 | . | 70 |
| `other` | `intron_deleted` | `elsewhere` | . | . | . | 92 | . | . | . | . | 92 |
| `other` | `mapped_elsewhere` | `parent_without_intron` | . | . | . | 1 | . | . | . | . | 1 |
| `other` | `mapped_elsewhere` | `unclear` | . | . | . | 16 | . | 2 | . | . | 18 |
| `other` | `mapped_elsewhere` | `not_aligned` | . | . | . | . | . | . | 180 | . | 180 |
| `other` | `conflicting` | `parent_with_intron` | . | . | . | . | . | 1 | . | . | 1 |
| `other` | `conflicting` | `parent_without_intron` | . | . | . | 44 | . | . | . | . | 44 |
| `other` | `conflicting` | `elsewhere` | . | . | . | 129 | . | 1 | . | . | 130 |
| `other` | `unclear` | `parent_without_intron` | . | . | . | 26 | . | . | . | . | 26 |
| `other` | `unclear` | `unclear` | . | . | . | 1 | . | . | . | . | 1 |
| `other` | `unclear` | `not_aligned` | . | . | . | . | . | . | 72 | . | 72 |

Of those with an exon of another gene: the readings with an exon and an annotated intron of one other gene, by the length of that intron (`rows_with_an_exon_and_an_intron_of_one_other_gene_by_category_and_intron_length`): **[ran]**

| Kind | Class in run 003 | Category in run 006 | Intron up to 150 bases | Up to 1,000 | Longer | All |
|---|---|---|---:|---:|---:|---:|
| `same` | `mapped_elsewhere` | `elsewhere` | 852 | 0 | 0 | 852 |
| `opposed` | `intron_present` | `elsewhere` | 228 | 0 | 0 | 228 |

And the readings with exons of one other gene at both bases, by whether an annotated intron of that gene lies between the bases (`rows_with_exons_of_one_other_gene_by_category_and_its_introns_between`): **[ran]**

| Kind | Class in run 003 | Category in run 006 | No intron between | One or more | All |
|---|---|---|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 200 | 0 | 200 |
| `same` | `mapped_elsewhere` | `elsewhere` | 2,347 | 5 | 2,352 |
| `opposed` | `intron_present` | `elsewhere` | 385 | 0 | 385 |
