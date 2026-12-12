**`SRR835228_2.fastq.gz` put together from its two copies** (job 41717680, `provenance/scripts/repair_from_copies.sbatch`). The job compared the two copies again before it changed anything (`run-logs/repair/SRR835228_2.fastq.gz.compare.before.txt`): **[ran]**

```
5 stretches, 1001 bytes that differ, of 9800891033 and 9800891033 bytes
```

The result is the copy that was fetched in ranges, with the bytes of the copy of the correction in each stretch where the copy of the ranges holds the message (`run-logs/repair/SRR835228_2.fastq.gz.patched.tsv`): **[ran]**

| First byte | Last byte | Bytes | The message of the server is in | The bytes of the result are from |
|---:|---:|---:|---|---|
| 1,355,515,102 | 1,355,515,302 | 201 | the copy of the correction | kept, the copy of the ranges |
| 5,335,329,946 | 5,335,330,146 | 201 | the copy of the ranges | the copy of the correction |
| 7,933,528,121 | 7,933,528,321 | 201 | the copy of the ranges | the copy of the correction |
| 8,643,243,326 | 8,643,243,526 | 201 | the copy of the correction | kept, the copy of the ranges |
| 8,791,277,368 | 8,791,277,568 | 201 | the copy of the ranges | the copy of the correction |

3 stretches and 603 bytes were written from the copy of the correction, of 9,800,891,033 bytes. Every byte of the result was fetched from the location of the archive's table. **[ran]**

The result against each of the two copies, by the same script (`run-logs/repair/SRR835228_2.fastq.gz.compare.after.txt`; the first line is against the copy of the correction, the second against the copy of the ranges): **[ran]**

```
2 stretches, 400 bytes that differ, of 9800891033 and 9800891033 bytes
3 stretches, 601 bytes that differ, of 9800891033 and 9800891033 bytes
```

The same job as after a fetch then ran `cmp` on the result and the copy of the correction (`run-logs/refetch/SRR835228_2.fastq.gz.cmp.txt`): **[ran]**

```
+ [17:39:02] stat -c '%s bytes: %n' fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs
9800891033 bytes: fastq/SRR835228_2.fastq.gz
9800891033 bytes: set-aside/SRR835228_2.fastq.gz.checksum_differs
+ [17:39:02] cmp fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs
fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs differ: char 1355515102, line 4923386
+ [17:39:05] true
```

What the `archive` command printed when it was run again for `SRR835228` after that (`run-logs/refetch/SRR835228.archive.txt`): **[ran]**

```
SRR835228: verified
```

The MD5 of the result is `14b9557e750a8aaf75447137066538ec`, and the archive's table gives `14b9557e750a8aaf75447137066538ec`: the same. The status of `SRR835228` is `verified`. **[ran]**
