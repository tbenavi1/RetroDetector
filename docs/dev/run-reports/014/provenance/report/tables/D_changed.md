**What run 013 changed** (`short/joint.changed_rows.tsv`, from `docs/dev/run-reports/013/compare/rule.changed_rows.tsv` of this checkout; the job wrote "the table of changed rows is in the checkout"). The script printed (`provenance/run-logs/D.changed.txt`): **[ran]**

```
13 changed rows at 1 drawn introns
```

`short/joint.changed_rows.tsv`, whole: **[ran]**

| Selection | Stratum | Line | Gene | Contig | Drawn start | Drawn end | Changed rows | Their molecules | Rows by the category before and after |
|---|---|---:|---|---|---:|---:|---:|---:|---|
| singleton | joint | 669 | `CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | 13 | 13 | `parent_with_intron>unclear:13` |

**13 changed rows of 13 molecules are at this intron,** `parent_with_intron>unclear:13`. The specification gives 13 rows of 13 molecules, all from `parent_with_intron` to `unclear`, from the report of run 013 as it was proposed: this holds. **[ran]**

The tables of this step are of the rows of run 010, before that change. The report of run 013 gives the support of this intron as 585 before the change and 595 after it (`docs/dev/run-reports/013/compare/rule.introns.tsv`). This run did not count the support of run 013 again. **[read]**
