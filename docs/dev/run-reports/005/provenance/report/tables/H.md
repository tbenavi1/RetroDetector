#### H1. `original`: junctions by what the alignment to the whole assembly held, the eight comparisons side by side

| Setting | Places of | In | Places | Junctions | `row_between_the_flanks` | `flank_identity` | `exon_not_aligned` | `flank_not_aligned` | `junction_not_covered` | `alignment_beside_the_place` | `junction_aligned_outside_the_flanks` | `alignment_on_the_other_strand_only` | `no_alignment_between_the_flanks` | `junctions_set_aside_with_a_row_between_the_flanks` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `a4` | `ref` | 25 | 49 | 0 | 2 | 0 | 3 | 6 | 1 | 14 | 0 | 23 | 0 |
| `k11_w3` | `a4` | `iso1` | 20 | 58 | 0 | 2 | 0 | 1 | 6 | 1 | 12 | 0 | 36 | 0 |
| `k11_w3` | `ref` | `a4` | 17 | 49 | 0 | 0 | 0 | 1 | 1 | 0 | 9 | 0 | 38 | 0 |
| `k11_w3` | `iso1` | `a4` | 18 | 41 | 0 | 2 | 0 | 2 | 2 | 0 | 4 | 0 | 31 | 0 |
| `k13_w5` | `a4` | `ref` | 16 | 48 | 0 | 3 | 0 | 2 | 0 | 7 | 5 | 1 | 30 | 0 |
| `k13_w5` | `a4` | `iso1` | 13 | 45 | 0 | 3 | 0 | 2 | 0 | 7 | 4 | 0 | 29 | 0 |
| `k13_w5` | `ref` | `a4` | 7 | 8 | 0 | 0 | 0 | 0 | 3 | 1 | 0 | 0 | 4 | 0 |
| `k13_w5` | `iso1` | `a4` | 6 | 9 | 0 | 0 | 0 | 0 | 3 | 1 | 0 | 0 | 5 | 0 |

#### H1. The same by place, by the junction that came furthest (`places_by_the_junction_that_came_furthest`)

| Setting | Places of | In | Places | `row_between_the_flanks` | `flank_identity` | `exon_not_aligned` | `flank_not_aligned` | `junction_not_covered` | `alignment_beside_the_place` | `junction_aligned_outside_the_flanks` | `alignment_on_the_other_strand_only` | `no_alignment_between_the_flanks` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `a4` | `ref` | 25 | 0 | 2 | 0 | 1 | 2 | 1 | 7 | 0 | 12 |
| `k11_w3` | `a4` | `iso1` | 20 | 0 | 2 | 0 | 1 | 2 | 1 | 4 | 0 | 10 |
| `k11_w3` | `ref` | `a4` | 17 | 0 | 0 | 0 | 1 | 1 | 0 | 4 | 0 | 11 |
| `k11_w3` | `iso1` | `a4` | 18 | 0 | 1 | 0 | 1 | 2 | 0 | 3 | 0 | 11 |
| `k13_w5` | `a4` | `ref` | 16 | 0 | 2 | 0 | 1 | 0 | 2 | 4 | 1 | 6 |
| `k13_w5` | `a4` | `iso1` | 13 | 0 | 2 | 0 | 1 | 0 | 2 | 3 | 0 | 5 |
| `k13_w5` | `ref` | `a4` | 7 | 0 | 0 | 0 | 0 | 2 | 1 | 0 | 0 | 4 |
| `k13_w5` | `iso1` | `a4` | 6 | 0 | 0 | 0 | 0 | 2 | 1 | 0 | 0 | 3 |

#### H1. Places with the reason `sequence_in_other_without_junction_rows`, and the places that `prepare` took

| Setting | Places of | In | Places with the reason | Of them set aside | Places in `targets.tsv` | What `prepare` printed |
|---|---|---|---:|---:|---:|---|
| `k11_w3` | `a4` | `ref` | 28 | 3 | 25 | 25 places, 44 transcripts |
| `k11_w3` | `a4` | `iso1` | 23 | 3 | 20 | 20 places, 44 transcripts |
| `k11_w3` | `ref` | `a4` | 17 | 0 | 17 | 17 places, 33 transcripts |
| `k11_w3` | `iso1` | `a4` | 18 | 0 | 18 | 18 places, 27 transcripts |
| `k13_w5` | `a4` | `ref` | 19 | 3 | 16 | 16 places, 34 transcripts |
| `k13_w5` | `a4` | `iso1` | 16 | 3 | 13 | 13 places, 33 transcripts |
| `k13_w5` | `ref` | `a4` | 7 | 0 | 7 | 7 places, 8 transcripts |
| `k13_w5` | `iso1` | `a4` | 6 | 0 | 6 | 6 places, 9 transcripts |

#### H1. `recheck/k11_w3.a4.at_ref.original.tsv`, whole

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `set_aside` | `original` | `all_found` |
|---|---|---|---|---|---|---|
| stretch1 | a4:CM090839.1:5414770-5415198 | NM_001038743.1 | 4 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch3 | a4:CM090839.1:12773468-12773751 | NM_001014462.3 | 7 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_166756.3 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_205873.3 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_001298698.1 | 5 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_135082.3 | 5 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch6 | a4:CM090840.1:22754040-22754183 | NM_165415.2 | 1 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch7 | a4:CM090841.1:4994981-4995344 | NR_002020.1 | 1 | no | flank_identity | flank_identity |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169796.2 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169799.2 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch9 | a4:CM090841.1:10026334-10026488 | NM_169796.2 | 3 | no | junction_not_covered | junction_not_covered |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_080536.4 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_167334.2 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_167335.2 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch11 | a4:CM090841.1:19053440-19053776 | NM_143636.3 | 1 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_001274159.1 | 6 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_137571.2 | 6 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_079760.3 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_079760.3 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch14 | a4:CM090841.1:24094525-24094903 | NM_138043.5 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_001316628.1 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_130671.3 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_001298065.1 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_132196.3 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_001202185.1 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_140565.2 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031926.2 | 7 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031928.2 | 7 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031930.2 | 5 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001169850.1 | 5 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001169851.1 | 7 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch19 | a4:CM090843.1:15399501-15399739 | NM_142016.3 | 1 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch20 | a4:CM090843.1:22074795-22074851 | NM_079674.3 | 3 | no | alignment_beside_the_place | alignment_beside_the_place |
| stretch21 | a4:CM090843.1:26696304-26696578 | NM_001298086.1 | 7 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch22 | a4:CM090843.1:26924303-26924629 | NM_167335.2 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch23 | a4:CM090843.1:29238723-29239001 | NM_135313.3 | 2 | no | flank_identity | flank_identity |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276135.1 | 4 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276136.1 | 4 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001300651.1 | 4 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_143432.3 | 4 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_144361.2 | 4 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170405.2 | 5 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170406.2 | 4 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042785.2 | 11 | no | flank_not_aligned | flank_not_aligned |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042786.2 | 11 | no | flank_not_aligned | flank_not_aligned |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_143674.2 | 10 | no | flank_not_aligned | flank_not_aligned |

#### H2. Lines of `recheck/k11_w3.a4.at_ref.original.records.tsv`, by the answer of the record (`original`), up to 10 each, in the order of the file

The table has 32 lines, one per record and junction: `junction_aligned_outside_the_flanks` 20, `flank_identity` 2, `junction_not_covered` 6, `alignment_beside_the_place` 1, `flank_not_aligned` 3. **[ran]**

##### `row_between_the_flanks`: 0 lines

No line. **[ran]**

##### `flank_identity`: 2 lines, the first 2

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch23 | a4:CM090843.1:29238723-29239001 | NM_135313.3 | 2 | no | 48540 | NT_033777.3 | + | yes | 27049984 | 27241273 | flank_identity | 27050034 | 27050035 | 0 | 0 | where_the_place_would_lie | flank_identity | 27 | 25 | 0.7419 | 0.5676 |
| stretch7 | a4:CM090841.1:4994981-4995344 | NR_002020.1 | 1 | no | 107915 | NT_033778.4 | + | yes | 2957441 | 5044509 | flank_identity | 5044218 | 5044219 | 0 | 0 | where_the_place_would_lie | flank_identity | 27 | 30 | 0.5263 | 0.9000 |

##### `exon_not_aligned`: 0 lines

No line. **[ran]**

##### `flank_not_aligned`: 3 lines, the first 3

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042785.2 | 11 | no | 119233 | NC_004353.4 | + | yes | 633636 | 1200192 | flank_not_aligned | 1135295 | 1135296 | 0 | 0 | where_the_place_would_lie | flank_not_aligned | 30 | 2 | . | . |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042786.2 | 11 | no | 119235 | NC_004353.4 | + | yes | 633636 | 1200192 | flank_not_aligned | 1135295 | 1135296 | 0 | 0 | where_the_place_would_lie | flank_not_aligned | 30 | 2 | . | . |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_143674.2 | 10 | no | 119237 | NC_004353.4 | + | yes | 633636 | 1200192 | flank_not_aligned | 1135295 | 1135296 | 0 | 0 | where_the_place_would_lie | flank_not_aligned | 30 | 2 | . | . |

##### `junction_not_covered`: 6 lines, the first 6

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch9 | a4:CM090841.1:10026334-10026488 | NM_169796.2 | 3 | no | 109986 | NT_033778.4 | + | yes | 10104718 | 10107576 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001300651.1 | 4 | no | 113885 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170406.2 | 4 | no | 113888 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276136.1 | 4 | no | 113891 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_144361.2 | 4 | no | 113894 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170405.2 | 5 | no | 113897 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |

##### `alignment_beside_the_place`: 1 lines, the first 1

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch20 | a4:CM090843.1:22074795-22074851 | NM_079674.3 | 3 | no | 110165 | NT_033777.3 | - | yes | 19886743 | 19887911 | not_covered | . | . | . | . | beside_the_place | alignment_beside_the_place | . | . | . | . |

##### `junction_aligned_outside_the_flanks`: 20 lines, the first 10

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch15 | a4:CM090842.1:296678-297276 | NM_001316628.1 | 2 | no | 2133 | NT_037436.4 | + | yes | 201444 | 386847 | flank_not_aligned | 213694 | 275924 | 62229 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 4 | 0 | . | . |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_132196.3 | 2 | no | 8600 | NT_037436.4 | - | yes | 6498147 | 6956565 | flank_not_aligned | 6954077 | 6830514 | 123562 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_001298065.1 | 2 | no | 8603 | NT_037436.4 | - | yes | 6698888 | 6956565 | flank_not_aligned | 6954077 | 6830514 | 123562 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch21 | a4:CM090843.1:26696304-26696578 | NM_001298086.1 | 7 | no | 8725 | NT_033777.3 | + | yes | 24406333 | 25086038 | flank_not_aligned | 24488814 | 24496898 | 8083 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2 | 2 | no | 13545 | NC_004354.4 | + | yes | 9116276 | 9764239 | flank_not_aligned | 9169125 | 9294164 | 125038 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2 | 2 | no | 13546 | NC_004354.4 | + | yes | 9404724 | 11022816 | flank_not_aligned | 9694831 | 9694832 | 0 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch6 | a4:CM090840.1:22754040-22754183 | NM_165415.2 | 1 | no | 60757 | NT_033779.5 | + | yes | 22311927 | 22368776 | row:intron_like | 22312038 | 22354812 | 42773 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 30 | 30 | 1.0000 | 1.0000 |
| stretch14 | a4:CM090841.1:24094525-24094903 | NM_138043.5 | 2 | no | 81317 | NT_033778.4 | + | yes | 24116792 | 24123263 | row:intron_like | 24119606 | 24119896 | 289 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 30 | 30 | 1.0000 | 1.0000 |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031926.2 | 7 | no | 82225 | NT_037436.4 | + | yes | 16787060 | 16964946 | flank_not_aligned | 16960431 | 16963901 | 3469 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031928.2 | 7 | no | 82229 | NT_037436.4 | + | yes | 16787060 | 16964946 | flank_not_aligned | 16960431 | 16963901 | 3469 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |

##### `alignment_on_the_other_strand_only`: 0 lines

No line. **[ran]**

#### H3. `report`: the close-up alignments, places and junctions by `close_up`, the twelve files side by side

| Table of | Places of | In | Pass | Places | places: `without_intron` | places: `with_intron` | places: `other_rows` | places: `rows_elsewhere_only` | places: `no_row` | Junctions | junctions: `without_intron` | junctions: `with_intron` | junctions: `other_rows` | junctions: `rows_elsewhere_only` | junctions: `no_row` |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | 25 | 5 | 0 | 0 | 3 | 17 | 49 | 14 | 0 | 0 | 5 | 30 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | 20 | 2 | 0 | 0 | 3 | 15 | 58 | 25 | 0 | 0 | 5 | 28 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | 17 | 6 | 0 | 0 | 0 | 11 | 49 | 8 | 0 | 0 | 0 | 41 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | 18 | 3 | 0 | 0 | 0 | 15 | 41 | 3 | 0 | 0 | 0 | 38 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | 16 | 4 | 0 | 0 | 2 | 10 | 48 | 5 | 0 | 0 | 3 | 40 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | 16 | 7 | 0 | 0 | 2 | 7 | 48 | 29 | 0 | 0 | 3 | 16 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | 13 | 1 | 0 | 0 | 2 | 10 | 45 | 2 | 0 | 0 | 3 | 40 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | 13 | 4 | 0 | 0 | 2 | 7 | 45 | 26 | 0 | 0 | 3 | 16 |
| `k13_w5` | `ref` | `a4` | `local_k13_w5` | 7 | 2 | 0 | 0 | 0 | 5 | 8 | 2 | 0 | 0 | 0 | 6 |
| `k13_w5` | `ref` | `a4` | `local_k11_w3` | 7 | 3 | 0 | 0 | 1 | 3 | 8 | 3 | 0 | 0 | 1 | 4 |
| `k13_w5` | `iso1` | `a4` | `local_k13_w5` | 6 | 1 | 0 | 0 | 0 | 5 | 9 | 1 | 0 | 0 | 0 | 8 |
| `k13_w5` | `iso1` | `a4` | `local_k11_w3` | 6 | 3 | 0 | 0 | 0 | 3 | 9 | 3 | 0 | 0 | 0 | 6 |

#### H3. The two answers junction by junction (`junctions_by_original_and_close_up`)

One row per comparison, pass, and answer of `original` that a junction has. Each number is a count of junctions: the same place, transcript, and junction in both answers. **[ran]**

| Table of | Places of | In | Pass | `original` | Junctions | `without_intron` | `with_intron` | `other_rows` | `rows_elsewhere_only` | `no_row` |
|---|---|---|---|---|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `flank_identity` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `flank_not_aligned` | 3 | 3 | 0 | 0 | 0 | 0 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `junction_not_covered` | 6 | 0 | 0 | 0 | 0 | 6 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `alignment_beside_the_place` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 14 | 8 | 0 | 0 | 1 | 5 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `no_alignment_between_the_flanks` | 23 | 3 | 0 | 0 | 4 | 16 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `flank_identity` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `flank_not_aligned` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `junction_not_covered` | 6 | 0 | 0 | 0 | 0 | 6 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `alignment_beside_the_place` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 12 | 5 | 0 | 0 | 1 | 6 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `no_alignment_between_the_flanks` | 36 | 20 | 0 | 0 | 4 | 12 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | `flank_not_aligned` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | `junction_not_covered` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 9 | 0 | 0 | 0 | 0 | 9 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | `no_alignment_between_the_flanks` | 38 | 8 | 0 | 0 | 0 | 30 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `flank_identity` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `junction_not_covered` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 4 | 0 | 0 | 0 | 0 | 4 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `no_alignment_between_the_flanks` | 31 | 3 | 0 | 0 | 0 | 28 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `flank_identity` | 3 | 2 | 0 | 0 | 0 | 1 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `alignment_beside_the_place` | 7 | 0 | 0 | 0 | 0 | 7 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `junction_aligned_outside_the_flanks` | 5 | 1 | 0 | 0 | 1 | 3 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `alignment_on_the_other_strand_only` | 1 | 1 | 0 | 0 | 0 | 0 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `no_alignment_between_the_flanks` | 30 | 1 | 0 | 0 | 2 | 27 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `flank_identity` | 3 | 2 | 0 | 0 | 0 | 1 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `alignment_beside_the_place` | 7 | 0 | 0 | 0 | 0 | 7 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 5 | 3 | 0 | 0 | 1 | 1 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `alignment_on_the_other_strand_only` | 1 | 1 | 0 | 0 | 0 | 0 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `no_alignment_between_the_flanks` | 30 | 23 | 0 | 0 | 2 | 5 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `flank_identity` | 3 | 2 | 0 | 0 | 0 | 1 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `alignment_beside_the_place` | 7 | 0 | 0 | 0 | 0 | 7 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `junction_aligned_outside_the_flanks` | 4 | 0 | 0 | 0 | 1 | 3 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `no_alignment_between_the_flanks` | 29 | 0 | 0 | 0 | 2 | 27 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `flank_identity` | 3 | 2 | 0 | 0 | 0 | 1 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `alignment_beside_the_place` | 7 | 0 | 0 | 0 | 0 | 7 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 4 | 2 | 0 | 0 | 1 | 1 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `no_alignment_between_the_flanks` | 29 | 22 | 0 | 0 | 2 | 5 |
| `k13_w5` | `ref` | `a4` | `local_k13_w5` | `junction_not_covered` | 3 | 0 | 0 | 0 | 0 | 3 |
| `k13_w5` | `ref` | `a4` | `local_k13_w5` | `alignment_beside_the_place` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k13_w5` | `ref` | `a4` | `local_k13_w5` | `no_alignment_between_the_flanks` | 4 | 2 | 0 | 0 | 0 | 2 |
| `k13_w5` | `ref` | `a4` | `local_k11_w3` | `junction_not_covered` | 3 | 0 | 0 | 0 | 0 | 3 |
| `k13_w5` | `ref` | `a4` | `local_k11_w3` | `alignment_beside_the_place` | 1 | 1 | 0 | 0 | 0 | 0 |
| `k13_w5` | `ref` | `a4` | `local_k11_w3` | `no_alignment_between_the_flanks` | 4 | 2 | 0 | 0 | 1 | 1 |
| `k13_w5` | `iso1` | `a4` | `local_k13_w5` | `junction_not_covered` | 3 | 0 | 0 | 0 | 0 | 3 |
| `k13_w5` | `iso1` | `a4` | `local_k13_w5` | `alignment_beside_the_place` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k13_w5` | `iso1` | `a4` | `local_k13_w5` | `no_alignment_between_the_flanks` | 5 | 1 | 0 | 0 | 0 | 4 |
| `k13_w5` | `iso1` | `a4` | `local_k11_w3` | `junction_not_covered` | 3 | 0 | 0 | 0 | 0 | 3 |
| `k13_w5` | `iso1` | `a4` | `local_k11_w3` | `alignment_beside_the_place` | 1 | 1 | 0 | 0 | 0 | 0 |
| `k13_w5` | `iso1` | `a4` | `local_k11_w3` | `no_alignment_between_the_flanks` | 5 | 2 | 0 | 0 | 0 | 3 |

#### H3. `recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.tsv`, whole

| `stretch` | `place_id` | `junctions` | `close_up` | `rows_by_state` | `rows` | `original` |
|---|---|---|---|---|---|---|
| stretch1 | a4:CM090839.1:5414770-5415198 | NM_001038743.1:4 | no_row | . | . | no_alignment_between_the_flanks |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2:2 | no_row | . | . | junction_aligned_outside_the_flanks |
| stretch3 | a4:CM090839.1:12773468-12773751 | NM_001014462.3:7 | no_row | . | . | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_166756.3:3;NM_205873.3:3 | no_row | . | . | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_001298698.1:5;NM_135082.3:5 | without_intron | no_intron:2 | NM_001298698.1:5\|no_intron\|5466138\|5466139\|+\|where_the_place_would_lie;NM_135082.3:5\|no_intron\|5466138\|5466139\|+\|where_the_place_would_lie | no_alignment_between_the_flanks |
| stretch6 | a4:CM090840.1:22754040-22754183 | NM_165415.2:1 | no_row | . | . | junction_aligned_outside_the_flanks |
| stretch7 | a4:CM090841.1:4994981-4995344 | NR_002020.1:1 | no_row | . | . | flank_identity |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169796.2:2;NM_169799.2:2 | rows_elsewhere_only | . | NM_169796.2:2\|no_intron\|10106047\|10106048\|+\|outside_the_flanks;NM_169799.2:2\|no_intron\|10106047\|10106048\|+\|outside_the_flanks | no_alignment_between_the_flanks |
| stretch9 | a4:CM090841.1:10026334-10026488 | NM_169796.2:3 | no_row | . | . | junction_not_covered |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_080536.4:2;NM_167334.2:2;NM_167335.2:3 | no_row | . | . | no_alignment_between_the_flanks |
| stretch11 | a4:CM090841.1:19053440-19053776 | NM_143636.3:1 | no_row | . | . | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_001274159.1:6;NM_137571.2:6 | no_row | . | . | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1:2,3;NM_079760.3:2,3 | no_row | . | . | no_alignment_between_the_flanks |
| stretch14 | a4:CM090841.1:24094525-24094903 | NM_138043.5:2 | rows_elsewhere_only | . | NM_138043.5:2\|intron_like\|24119606\|24119896\|+\|outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_001316628.1:2;NM_130671.3:2 | without_intron | no_intron:2 | NM_001316628.1:2\|no_intron\|275723\|275724\|+\|where_the_place_would_lie;NM_130671.3:2\|no_intron\|275723\|275724\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_001298065.1:2;NM_132196.3:2 | without_intron | no_intron:2 | NM_001298065.1:2\|no_intron\|6953933\|6953929\|-\|where_the_place_would_lie;NM_132196.3:2\|no_intron\|6953933\|6953929\|-\|where_the_place_would_lie | junction_aligned_outside_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_001202185.1:2;NM_140565.2:2 | rows_elsewhere_only | . | NM_001202185.1:2\|intron_like\|15979407\|15979468\|+\|outside_the_flanks;NM_140565.2:2\|intron_like\|15979407\|15979468\|+\|outside_the_flanks | no_alignment_between_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031926.2:7;NM_001031928.2:7;NM_001031930.2:5;NM_001169850.1:5;NM_001169851.1:7 | without_intron | no_intron:5 | NM_001031926.2:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie;NM_001031928.2:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie;NM_001031930.2:5\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie;NM_001169850.1:5\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie;NM_001169851.1:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks |
| stretch19 | a4:CM090843.1:15399501-15399739 | NM_142016.3:1 | no_row | . | . | no_alignment_between_the_flanks |
| stretch20 | a4:CM090843.1:22074795-22074851 | NM_079674.3:3 | no_row | . | . | alignment_beside_the_place |
| stretch21 | a4:CM090843.1:26696304-26696578 | NM_001298086.1:7 | no_row | . | . | junction_aligned_outside_the_flanks |
| stretch22 | a4:CM090843.1:26924303-26924629 | NM_167335.2:3 | no_row | . | . | no_alignment_between_the_flanks |
| stretch23 | a4:CM090843.1:29238723-29239001 | NM_135313.3:2 | no_row | . | . | flank_identity |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276135.1:4;NM_001276136.1:4;NM_001300651.1:4;NM_143432.3:4;NM_144361.2:4;NM_170405.2:5;NM_170406.2:4 | no_row | . | . | junction_not_covered |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042785.2:11;NM_001042786.2:11;NM_143674.2:10 | without_intron | no_intron:3 | NM_001042785.2:11\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie;NM_001042786.2:11\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie;NM_143674.2:10\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie | flank_not_aligned |

#### H3. `recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.junctions.tsv`, whole

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `close_up` | `rows_by_state` | `rows` | `original` | `all_found` |
|---|---|---|---|---|---|---|---|---|
| stretch1 | a4:CM090839.1:5414770-5415198 | NM_001038743.1 | 4 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2 | 2 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch3 | a4:CM090839.1:12773468-12773751 | NM_001014462.3 | 7 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_166756.3 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_205873.3 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_001298698.1 | 5 | without_intron | no_intron:1 | NM_001298698.1:5\|no_intron\|5466138\|5466139\|+\|where_the_place_would_lie | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_135082.3 | 5 | without_intron | no_intron:1 | NM_135082.3:5\|no_intron\|5466138\|5466139\|+\|where_the_place_would_lie | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch6 | a4:CM090840.1:22754040-22754183 | NM_165415.2 | 1 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch7 | a4:CM090841.1:4994981-4995344 | NR_002020.1 | 1 | no_row | . | . | flank_identity | flank_identity |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169796.2 | 2 | rows_elsewhere_only | . | NM_169796.2:2\|no_intron\|10106047\|10106048\|+\|outside_the_flanks | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169799.2 | 2 | rows_elsewhere_only | . | NM_169799.2:2\|no_intron\|10106047\|10106048\|+\|outside_the_flanks | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch9 | a4:CM090841.1:10026334-10026488 | NM_169796.2 | 3 | no_row | . | . | junction_not_covered | junction_not_covered |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_080536.4 | 2 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_167334.2 | 2 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_167335.2 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch11 | a4:CM090841.1:19053440-19053776 | NM_143636.3 | 1 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_001274159.1 | 6 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_137571.2 | 6 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1 | 2 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_079760.3 | 2 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_079760.3 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch14 | a4:CM090841.1:24094525-24094903 | NM_138043.5 | 2 | rows_elsewhere_only | . | NM_138043.5:2\|intron_like\|24119606\|24119896\|+\|outside_the_flanks | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_001316628.1 | 2 | without_intron | no_intron:1 | NM_001316628.1:2\|no_intron\|275723\|275724\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_130671.3 | 2 | without_intron | no_intron:1 | NM_130671.3:2\|no_intron\|275723\|275724\|+\|where_the_place_would_lie | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_001298065.1 | 2 | without_intron | no_intron:1 | NM_001298065.1:2\|no_intron\|6953933\|6953929\|-\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_132196.3 | 2 | without_intron | no_intron:1 | NM_132196.3:2\|no_intron\|6953933\|6953929\|-\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_001202185.1 | 2 | rows_elsewhere_only | . | NM_001202185.1:2\|intron_like\|15979407\|15979468\|+\|outside_the_flanks | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_140565.2 | 2 | rows_elsewhere_only | . | NM_140565.2:2\|intron_like\|15979407\|15979468\|+\|outside_the_flanks | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031926.2 | 7 | without_intron | no_intron:1 | NM_001031926.2:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031928.2 | 7 | without_intron | no_intron:1 | NM_001031928.2:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031930.2 | 5 | without_intron | no_intron:1 | NM_001031930.2:5\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001169850.1 | 5 | without_intron | no_intron:1 | NM_001169850.1:5\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001169851.1 | 7 | without_intron | no_intron:1 | NM_001169851.1:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch19 | a4:CM090843.1:15399501-15399739 | NM_142016.3 | 1 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch20 | a4:CM090843.1:22074795-22074851 | NM_079674.3 | 3 | no_row | . | . | alignment_beside_the_place | alignment_beside_the_place |
| stretch21 | a4:CM090843.1:26696304-26696578 | NM_001298086.1 | 7 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch22 | a4:CM090843.1:26924303-26924629 | NM_167335.2 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch23 | a4:CM090843.1:29238723-29239001 | NM_135313.3 | 2 | no_row | . | . | flank_identity | flank_identity |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276135.1 | 4 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276136.1 | 4 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001300651.1 | 4 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_143432.3 | 4 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_144361.2 | 4 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170405.2 | 5 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170406.2 | 4 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042785.2 | 11 | without_intron | no_intron:1 | NM_001042785.2:11\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie | flank_not_aligned | flank_not_aligned |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042786.2 | 11 | without_intron | no_intron:1 | NM_001042786.2:11\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie | flank_not_aligned | flank_not_aligned |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_143674.2 | 10 | without_intron | no_intron:1 | NM_143674.2:10\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie | flank_not_aligned | flank_not_aligned |

#### H4. `k13_w5`: the two passes side by side, per comparison

| Places of | In | Counted | `close_up` | Pass `local_k13_w5` | Pass `local_k11_w3` |
|---|---|---|---|---:|---:|
| `a4` | `ref` | places | `without_intron` | 4 | 7 |
| `a4` | `ref` | places | `with_intron` | 0 | 0 |
| `a4` | `ref` | places | `other_rows` | 0 | 0 |
| `a4` | `ref` | places | `rows_elsewhere_only` | 2 | 2 |
| `a4` | `ref` | places | `no_row` | 10 | 7 |
| `a4` | `ref` | junctions | `without_intron` | 5 | 29 |
| `a4` | `ref` | junctions | `with_intron` | 0 | 0 |
| `a4` | `ref` | junctions | `other_rows` | 0 | 0 |
| `a4` | `ref` | junctions | `rows_elsewhere_only` | 3 | 3 |
| `a4` | `ref` | junctions | `no_row` | 40 | 16 |
| `a4` | `iso1` | places | `without_intron` | 1 | 4 |
| `a4` | `iso1` | places | `with_intron` | 0 | 0 |
| `a4` | `iso1` | places | `other_rows` | 0 | 0 |
| `a4` | `iso1` | places | `rows_elsewhere_only` | 2 | 2 |
| `a4` | `iso1` | places | `no_row` | 10 | 7 |
| `a4` | `iso1` | junctions | `without_intron` | 2 | 26 |
| `a4` | `iso1` | junctions | `with_intron` | 0 | 0 |
| `a4` | `iso1` | junctions | `other_rows` | 0 | 0 |
| `a4` | `iso1` | junctions | `rows_elsewhere_only` | 3 | 3 |
| `a4` | `iso1` | junctions | `no_row` | 40 | 16 |
| `ref` | `a4` | places | `without_intron` | 2 | 3 |
| `ref` | `a4` | places | `with_intron` | 0 | 0 |
| `ref` | `a4` | places | `other_rows` | 0 | 0 |
| `ref` | `a4` | places | `rows_elsewhere_only` | 0 | 1 |
| `ref` | `a4` | places | `no_row` | 5 | 3 |
| `ref` | `a4` | junctions | `without_intron` | 2 | 3 |
| `ref` | `a4` | junctions | `with_intron` | 0 | 0 |
| `ref` | `a4` | junctions | `other_rows` | 0 | 0 |
| `ref` | `a4` | junctions | `rows_elsewhere_only` | 0 | 1 |
| `ref` | `a4` | junctions | `no_row` | 6 | 4 |
| `iso1` | `a4` | places | `without_intron` | 1 | 3 |
| `iso1` | `a4` | places | `with_intron` | 0 | 0 |
| `iso1` | `a4` | places | `other_rows` | 0 | 0 |
| `iso1` | `a4` | places | `rows_elsewhere_only` | 0 | 0 |
| `iso1` | `a4` | places | `no_row` | 5 | 3 |
| `iso1` | `a4` | junctions | `without_intron` | 1 | 3 |
| `iso1` | `a4` | junctions | `with_intron` | 0 | 0 |
| `iso1` | `a4` | junctions | `other_rows` | 0 | 0 |
| `iso1` | `a4` | junctions | `rows_elsewhere_only` | 0 | 0 |
| `iso1` | `a4` | junctions | `no_row` | 8 | 6 |

#### H4. `k13_w5`: each junction in the two passes (rows `local_k13_w5`, columns `local_k11_w3`), from the two `recheck.junctions.tsv` tables

##### Places of `a4` in `ref`: 48 junctions

| `local_k13_w5` / `local_k11_w3` | `without_intron` | `rows_elsewhere_only` | `no_row` |
|---|---:|---:|---:|
| `without_intron` | 5 | 0 | 0 |
| `rows_elsewhere_only` | 0 | 3 | 0 |
| `no_row` | 24 | 0 | 16 |

##### Places of `a4` in `iso1`: 45 junctions

| `local_k13_w5` / `local_k11_w3` | `without_intron` | `rows_elsewhere_only` | `no_row` |
|---|---:|---:|---:|
| `without_intron` | 2 | 0 | 0 |
| `rows_elsewhere_only` | 0 | 3 | 0 |
| `no_row` | 24 | 0 | 16 |

##### Places of `ref` in `a4`: 8 junctions

| `local_k13_w5` / `local_k11_w3` | `without_intron` | `rows_elsewhere_only` | `no_row` |
|---|---:|---:|---:|
| `without_intron` | 1 | 1 | 0 |
| `rows_elsewhere_only` | 0 | 0 | 0 |
| `no_row` | 2 | 0 | 4 |

##### Places of `iso1` in `a4`: 9 junctions

| `local_k13_w5` / `local_k11_w3` | `without_intron` | `no_row` |
|---|---:|---:|
| `without_intron` | 1 | 0 |
| `no_row` | 2 | 6 |

#### H. The files as they are

`recheck/k11_w3.a4.at_ref.original.json`

```json
{
  "records": 122155,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 25,
  "junctions": 49,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 3,
    "junction_not_covered": 6,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 14,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 23
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 7,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 12
  }
}
```

`recheck/k11_w3.a4.at_iso1.original.json`

```json
{
  "records": 161276,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 20,
  "junctions": 58,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 6,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 12,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 36
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 10
  }
}
```

`recheck/k11_w3.ref.at_a4.original.json`

```json
{
  "records": 160612,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 17,
  "junctions": 49,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 1,
    "alignment_beside_the_place": 0,
    "junction_aligned_outside_the_flanks": 9,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 38
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 1,
    "alignment_beside_the_place": 0,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 11
  }
}
```

`recheck/k11_w3.iso1.at_a4.original.json`

```json
{
  "records": 160612,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 18,
  "junctions": 41,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 2,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 0,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 31
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 1,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 0,
    "junction_aligned_outside_the_flanks": 3,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 11
  }
}
```

`recheck/k13_w5.a4.at_ref.original.json`

```json
{
  "records": 73958,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 16,
  "junctions": 48,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 3,
    "exon_not_aligned": 0,
    "flank_not_aligned": 2,
    "junction_not_covered": 0,
    "alignment_beside_the_place": 7,
    "junction_aligned_outside_the_flanks": 5,
    "alignment_on_the_other_strand_only": 1,
    "no_alignment_between_the_flanks": 30
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 0,
    "alignment_beside_the_place": 2,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 1,
    "no_alignment_between_the_flanks": 6
  }
}
```

`recheck/k13_w5.a4.at_iso1.original.json`

```json
{
  "records": 105847,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 13,
  "junctions": 45,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 3,
    "exon_not_aligned": 0,
    "flank_not_aligned": 2,
    "junction_not_covered": 0,
    "alignment_beside_the_place": 7,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 29
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 0,
    "alignment_beside_the_place": 2,
    "junction_aligned_outside_the_flanks": 3,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 5
  }
}
```

`recheck/k13_w5.ref.at_a4.original.json`

```json
{
  "records": 109000,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 7,
  "junctions": 8,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 0,
    "junction_not_covered": 3,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 0,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 4
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 0,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 0,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 4
  }
}
```

`recheck/k13_w5.iso1.at_a4.original.json`

```json
{
  "records": 109000,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 6,
  "junctions": 9,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 0,
    "junction_not_covered": 3,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 0,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 5
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 0,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 0,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 3
  }
}
```

`recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.json`

```json
{
  "places": 25,
  "close_up": {
    "without_intron": 5,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 17
  },
  "junctions": 49,
  "junctions_by_close_up": {
    "without_intron": 14,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 5,
    "no_row": 30
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 6
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 8,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 5
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 4,
      "no_row": 16
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 3
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 9
    }
  }
}
```

`recheck/k11_w3.a4.at_iso1.local_k11_w3.recheck.json`

```json
{
  "places": 20,
  "close_up": {
    "without_intron": 2,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 15
  },
  "junctions": 58,
  "junctions_by_close_up": {
    "without_intron": 25,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 5,
    "no_row": 28
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 6
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 5,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 6
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 20,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 4,
      "no_row": 12
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 7
    }
  }
}
```

`recheck/k11_w3.ref.at_a4.local_k11_w3.recheck.json`

```json
{
  "places": 17,
  "close_up": {
    "without_intron": 6,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 11
  },
  "junctions": 49,
  "junctions_by_close_up": {
    "without_intron": 8,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 41
  },
  "junctions_by_original_and_close_up": {
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 9
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 8,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 30
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_not_aligned": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 4,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    }
  }
}
```

`recheck/k11_w3.iso1.at_a4.local_k11_w3.recheck.json`

```json
{
  "places": 18,
  "close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 15
  },
  "junctions": 41,
  "junctions_by_close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 38
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 4
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 28
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 9
    }
  }
}
```

`recheck/k13_w5.a4.at_ref.local_k13_w5.recheck.json`

```json
{
  "places": 16,
  "close_up": {
    "without_intron": 4,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 2,
    "no_row": 10
  },
  "junctions": 48,
  "junctions_by_close_up": {
    "without_intron": 5,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 40
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 3
    },
    "alignment_on_the_other_strand_only": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 27
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    },
    "alignment_on_the_other_strand_only": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 4
    }
  }
}
```

`recheck/k13_w5.a4.at_ref.local_k11_w3.recheck.json`

```json
{
  "places": 16,
  "close_up": {
    "without_intron": 7,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 2,
    "no_row": 7
  },
  "junctions": 48,
  "junctions_by_close_up": {
    "without_intron": 29,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 16
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    },
    "alignment_on_the_other_strand_only": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 23,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 5
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    },
    "alignment_on_the_other_strand_only": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    }
  }
}
```

`recheck/k13_w5.a4.at_iso1.local_k13_w5.recheck.json`

```json
{
  "places": 13,
  "close_up": {
    "without_intron": 1,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 2,
    "no_row": 10
  },
  "junctions": 45,
  "junctions_by_close_up": {
    "without_intron": 2,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 40
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 3
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 27
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 4
    }
  }
}
```

`recheck/k13_w5.a4.at_iso1.local_k11_w3.recheck.json`

```json
{
  "places": 13,
  "close_up": {
    "without_intron": 4,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 2,
    "no_row": 7
  },
  "junctions": 45,
  "junctions_by_close_up": {
    "without_intron": 26,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 16
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 22,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 5
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    }
  }
}
```

`recheck/k13_w5.ref.at_a4.local_k13_w5.recheck.json`

```json
{
  "places": 7,
  "close_up": {
    "without_intron": 2,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 5
  },
  "junctions": 8,
  "junctions_by_close_up": {
    "without_intron": 2,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 6
  },
  "junctions_by_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    }
  }
}
```

`recheck/k13_w5.ref.at_a4.local_k11_w3.recheck.json`

```json
{
  "places": 7,
  "close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 1,
    "no_row": 3
  },
  "junctions": 8,
  "junctions_by_close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 1,
    "no_row": 4
  },
  "junctions_by_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "alignment_beside_the_place": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    }
  }
}
```

`recheck/k13_w5.iso1.at_a4.local_k13_w5.recheck.json`

```json
{
  "places": 6,
  "close_up": {
    "without_intron": 1,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 5
  },
  "junctions": 9,
  "junctions_by_close_up": {
    "without_intron": 1,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 8
  },
  "junctions_by_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 4
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    }
  }
}
```

`recheck/k13_w5.iso1.at_a4.local_k11_w3.recheck.json`

```json
{
  "places": 6,
  "close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 3
  },
  "junctions": 9,
  "junctions_by_close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 6
  },
  "junctions_by_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "alignment_beside_the_place": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    }
  }
}
```
