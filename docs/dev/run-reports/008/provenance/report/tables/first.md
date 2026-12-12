**This preflight is complete. No run failed.** All twelve runs are `verified` and measured, `summarize` printed nothing on standard error, and no line of `preflight.lines.tsv` says `a_planned_run_failed`. **It was not complete after its first pass,** and it got there by four steps that the specification does not provide for, each decided by Rhyker on 11 December 2026 (section 4). **[ran]**

**The first pass,** which the first commit of this pull request reported as partial (`61ad68f`): 4 planned runs could not be fetched and were technical failures (`SRR835228`, `SRR835242`, `SRR933575`, `SRR933600`). `SRR018591`, which is marked `if_the_preflight_passes`, could not be fetched either, so that by the specification the answer of step E was no. Every failure was a connection, and no file had a checksum that differs (section 6). **[ran]**

**The correction.** The specification allows one second fetch and no more, so the correction waited for a decision. Rhyker decided that the 5 runs are fetched again, `SRR018591` among them, with a fetch that goes on from a part and tries again. The `archive`, `measure`, and `summarize` commands were run again for them (section 7). After it 3 of the 5 runs were `verified`, and 2 had a file with the bytes of the archive's table and another MD5: `SRR835228`, `SRR835242`. **[ran]**

**The files that were fetched again from the first byte.** Rhyker decided for each of the two files that it is fetched again whole, and nothing of the file with the other MD5 is used: `SRR835242_1.fastq.gz` on one connection, after which `SRR835242` was `verified`; `SRR835228_2.fastq.gz` in byte ranges at the same time, after which `SRR835228` was again `checksum_differs`: the new file had the bytes of the archive's table and a third MD5. (section 8) **[ran]**

**The cause.** The copies of the two files differ in 7 stretches of about 200 bytes and nowhere else. In each, one copy holds an error message of the archive's own server (`<Error><Code>ConnectionClosedException</Code>...`) in the place of the bytes of the file. The server wrote its message into the file that it was sending and went on, so the file has the right size and another MD5 (section 9). **[ran]**

**`SRR835228_2.fastq.gz` put together from its two copies.** Rhyker decided that the file is put together from the two copies on scratch, and that the run counts as a failed download if the MD5 does not match. The result is the copy that was fetched in ranges with 603 bytes of the other copy, in the 3 stretches where the first holds the message. The `archive` command gives the archive's MD5 for it, and `SRR835228` is `verified`. (section 9) **[ran]**

No copy with another MD5 is part of the result. They are kept on scratch under `set-aside/`. **[ran]**

The state after each of these steps is kept in this folder, under `first-pass/`, `after-correction/`, `after-first-refetch/`, and `after-second-refetch/` (section 10). **[ran]**
