**This preflight is PARTIAL.** 4 of the twelve runs are planned and not usable: `SRR835228`, `SRR835242`, `SRR933575`, `SRR933600`. What was tried for each is in section 6. The preflight is not complete until the failure is corrected and the steps are run again for those runs. **[ran]**

`SRR018591`, which is marked `if_the_preflight_passes`, is not verified either (`file_missing`), so by the specification the answer of step E is no. Its files could not be fetched: nothing was measured of its mates (section 9). **[ran]**

7 of the twelve runs are `verified` and measured. In each of them the mates are in step, and the two files hold the reads and bases of `runs.tsv` exactly. No file had a checksum that differs: every run that is not verified has a file that could not be fetched. **[ran]**
