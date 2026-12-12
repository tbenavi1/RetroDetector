The patterns of line 669 by molecule on the long reads (part L, step A), 162 molecules: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | mixed | mixed | mixed | mixed | mixed | 146 | 90.1% |
| `direct` | none | . | 0 | 0 | 5+ | 4 | 2.5% |
| `other` | before | . | 14 | 0 | 0 | 3 | 1.9% |
| `other` | none | . | 0 | 0 | 3 | 3 | 1.9% |
| `crossed` | both | D | 21 | 0 | 0 | 2 | 1.2% |
| `crossed` | both | D | 6 | 0 | 3 | 2 | 1.2% |
| `possible_shift` | after | . | 1 | 0 | 5+ | 1 | 0.6% |
| `crossed` | both | D | 59 | 0 | 0 | 1 | 0.6% |

The patterns of line 669 by molecule on the pairs of ISO1 (this step), 599 molecules: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 21 | 0 | 0 | 424 | 70.8% |
| `other` | none | . | 0 | 0 | 3 | 115 | 19.2% |
| `other` | before | . | 14 | 0 | 0 | 35 | 5.8% |
| `left_out` | both | D | 21 | 0 | 0 | 7 | 1.2% |
| `other` | mixed | mixed | mixed | mixed | mixed | 4 | 0.7% |
| `other` | before | . | 21 | 0 | 0 | 3 | 0.5% |
| `left_out` | mixed | mixed | mixed | mixed | mixed | 3 | 0.5% |
| `left_out` | none | . | 0 | 0 | 3 | 3 | 0.5% |
| `crossed` | both | D | 6 | 0 | 4 | 1 | 0.2% |
| `crossed` | mixed | mixed | mixed | mixed | mixed | 1 | 0.2% |
| `other` | before | . | 20 | 0 | 0 | 1 | 0.2% |
| `other` | none | . | 0 | 0 | 2 | 1 | 0.2% |
| `left_out` | both | D | 6 | 0 | 5+ | 1 | 0.2% |

On the long reads the pattern with the most molecules is `crossed` molecules whose rows of that class have more than one pattern (`mixed`), with 146 of 162 molecules (90.1%). On the pairs it is class `crossed`: both bases lack a read base, crossed by `D`, gap 21, 0 read bases inserted between the two bases, smaller flank 0, with 424 of 599 (70.8%). **Not the same pattern.** Of the 8 patterns of the long reads and the 13 of the pairs, 4 are in both tables. **[ran]** The two tables are each of one sample. No molecule of one sample is paired with a molecule of the other. **[read]** (the specification)

The three numbers of the joint failure, each within its sample: **[ran]**

|  | Long reads | Pairs of ISO1 |
|---|---:|---:|
| Molecules | 162 | 599 |
| That count | 162 | 585 |
| `direct` | 4 | 0 |
| With five aligned bases on each side on a row | 21 | 0 |
| With both boundary bases on a row | 157 | 161 |
| With each on another row and both on none | 17 | 0 |
