**What run 013 changed** (`short/inspect.changed_rows.tsv`, from `docs/dev/run-reports/013/compare/rule.changed_rows.tsv` of this checkout; the job wrote "the table of changed rows is in the checkout"). The script printed (`provenance/run-logs/C.changed.txt`): **[ran]**

```
0 changed rows at 3 drawn introns
```

`short/inspect.changed_rows.tsv`, whole: **[ran]**

| Selection | Stratum | Line | Gene | Contig | Drawn start | Drawn end | Changed rows | Their molecules | Rows by the category before and after |
|---|---|---:|---|---|---:|---:|---:|---:|---|
| draw | boundary | 842 | `CG40196` | `NT_033778.4` | 1,516,662 | 1,521,331 | 0 | 0 | `.` |
| targeted | boundary | 480 | `CG2033` | `NC_004354.4` | 13,337,540 | 13,337,602 | 0 | 0 | `.` |
| targeted | boundary | 533 | `CG3019` | `NC_004354.4` | 1,033,408 | 1,040,986 | 0 | 0 | `.` |

**None of the rows that run 013 changed is at one of the three introns of this step.** The specification says that in the report of run 013 as it was proposed none of the 37 is: the table of this checkout gives 0. **[ran]**
