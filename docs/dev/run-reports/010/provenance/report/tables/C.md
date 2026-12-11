`tags/audit.tsv`, whole, with its columns as lines: **[ran]**

|  | `archive` | `new` |
|---|---:|---:|
| `records` | 80,475,773 | 87,315,431 |
| `records_with_XA` | 0 | 0 |
| `records_with_XA_counted_directly` | 0 | 0 |
| `records_with_SA` | 66,052,819 | 71,200,271 |
| `records_with_SA_counted_directly` | 66,052,819 | 71,200,271 |
| `same` | yes | yes |
| `XA_places` | 0 | 0 |
| `XA_places_that_a_record_has` | 0 | 0 |
| `XA_places_added` | 0 | 0 |
| `XA_places_named_again` | 0 | 0 |
| `SA_places` | 1,177,239,852 | 1,334,758,502 |
| `SA_places_that_a_record_has` | 1,177,239,852 | 1,334,758,502 |
| `SA_places_without_a_record` | 0 | 0 |

The direct counts of `samtools view -c -d XA` and `-d SA`, as the job script recorded them (`provenance/run-logs/C.direct_counts.tsv`): **[ran]**

```
old_xa	0
old_sa	66052819
new_xa	0
new_sa	71200271
```

`tags/archive.summary.json`, whole: **[ran]**

```
{
  "reads": 14753873,
  "records": 80475773,
  "records_with_XA": 0,
  "XA_places": 0,
  "XA_places_that_a_record_has": 0,
  "XA_places_added": 0,
  "XA_places_named_again": 0,
  "records_with_SA": 66052819,
  "SA_places": 1177239852,
  "SA_places_that_a_record_has": 1177239852,
  "SA_places_without_a_record": 0,
  "records_written": 80475773
}
```

`tags/new.summary.json`, whole: **[ran]**

```
{
  "reads": 16047882,
  "records": 87315431,
  "records_with_XA": 0,
  "XA_places": 0,
  "XA_places_that_a_record_has": 0,
  "XA_places_added": 0,
  "XA_places_named_again": 0,
  "records_with_SA": 71200271,
  "SA_places": 1334758502,
  "SA_places_that_a_record_has": 1334758502,
  "SA_places_without_a_record": 0,
  "records_written": 87315431
}
```

**The expectation holds in both alignments:** no record with an `XA` tag, `XA_places_added` of 0, and `SA_places_without_a_record` of 0. Every audited `SA` entry had a corresponding alignment record, in the archived alignment and in the new one, and the two do not differ in any of this. `tag_audit.py` says `same` `yes` for both: the summaries' counts of tagged records are the direct counts. `tags/archive.made.tsv` and `tags/new.made.tsv` have 1 line each, the header. **[ran]**

The two alignments differ in size: the archived one has 80,475,773 records of 14,753,873 read names, and the new one 87,315,431 records of 16,047,882 read names. **[ran]** The specification names two differences of the command (`-R` and `-K 100000000`), and the transcripts are of another file of the same annotation. I did not look for which of these makes the difference. **[read]**

**Step G was not run:** `XA_places_added` of `tags/new.summary.json` is 0 (`provenance/run-logs/G.skipped.txt`). **[ran]**
