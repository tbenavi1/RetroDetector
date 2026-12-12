`cmp` stops at the first byte that differs. A script of mine, `compare_bytes.py`, goes on and gives every stretch of bytes in which two copies of a file differ (job 41714859; `run-logs/compare-bytes/`). It compares the compressed files as bytes and decompresses nothing. The job ran before the file was put together, so in its logs and in `FILE.stretch_bytes.tsv` the path `fastq/SRR835228_2.fastq.gz` is the copy of the ranges, which is now `set-aside/SRR835228_2.fastq.gz.checksum_differs.second`. What it printed for the two files: **[ran]**

```
SRR835228_2.fastq.gz.txt: 5 stretches, 1001 bytes that differ, of 9800891033 and 9800891033 bytes
SRR835242_1.fastq.gz.txt: 2 stretches, 398 bytes that differ, of 3812604138 and 3812604138 bytes
```

Every stretch in which the copies of a file differ, the copy that holds the message of the archive's server there, and the transfer that brought those bytes of that copy (`run-logs/compare-bytes/FILE.stretches.tsv` and `FILE.message.tsv`). For `SRR835242_1.fastq.gz` the other copy is the file that has the archive's MD5: **[ran]**

| File | First byte that differs | Last | Bytes that differ | The copy with the message | First byte of the message | Bytes of the message | The transfer of that copy | Without the message there |
|---|---:|---:|---:|---|---:|---:|---|---|
| `SRR835228_2.fastq.gz` | 1,355,515,102 | 1,355,515,302 | 200 | the copy of the correction | 1,355,515,102 | 201 | the part that the first pass left (one HTTPS transfer), bytes 1 to 5,527,236,608 | the copy fetched in ranges, the file put together |
| `SRR835228_2.fastq.gz` | 5,335,329,946 | 5,335,330,146 | 200 | the copy fetched in ranges | 5,335,329,946 | 201 | range 4 (HTTPS; 1 transfer with bytes), bytes 4,900,445,521 to 6,125,556,900 | the copy of the correction, the file put together |
| `SRR835228_2.fastq.gz` | 7,933,528,121 | 7,933,528,321 | 200 | the copy fetched in ranges | 7,933,528,121 | 201 | range 6 (HTTPS; 1 transfer with bytes), bytes 7,350,668,281 to 8,575,779,660 | the copy of the correction, the file put together |
| `SRR835228_2.fastq.gz` | 8,643,243,326 | 8,643,243,526 | 200 | the copy of the correction | 8,643,243,326 | 201 | attempt 3 of the correction (HTTPS, curl exit 0), bytes 8,045,738,172 to 9,800,891,033 | the copy fetched in ranges, the file put together |
| `SRR835228_2.fastq.gz` | 8,791,277,368 | 8,791,277,568 | 201 | the copy fetched in ranges | 8,791,277,368 | 201 | range 7 (FTP; 1 transfer with bytes), bytes 8,575,779,661 to 9,800,891,033 | the copy of the correction, the file put together |
| `SRR835242_1.fastq.gz` | 3,611,468,877 | 3,611,469,075 | 199 | the copy of the correction | 3,611,468,877 | 199 | attempt 1 of the correction (HTTPS, curl exit 0), bytes 1,082,167,746 to 3,812,604,138 | the file with the archive's MD5 |
| `SRR835242_1.fastq.gz` | 3,762,904,937 | 3,762,905,135 | 199 | the copy of the correction | 3,762,904,937 | 199 | attempt 1 of the correction (HTTPS, curl exit 0), bytes 1,082,167,746 to 3,812,604,138 | the file with the archive's MD5 |

In each of the 7 stretches one copy holds a line of text of the server in the place of the bytes of the file, and the other copy does not. The first of them, whole, and the numbers of the others (`run-logs/compare-bytes/FILE.message.tsv`): **[ran]**

```
<Error><Code>ConnectionClosedException</Code><Message>Premature end of Content-Length delimited message body (expected: 8,511,052,729; received: 65,676,797)</Message><ErrorMessage/><RequestId/></Error>
```

| File | First byte of the message | `expected` | `received` |
|---|---:|---:|---:|
| `SRR835228_2.fastq.gz` | 1,355,515,102 | 8,511,052,729 | 65,676,797 |
| `SRR835228_2.fastq.gz` | 5,335,329,946 | 4,493,355,673 | 27,794,585 |
| `SRR835228_2.fastq.gz` | 7,933,528,121 | 1,900,269,984 | 32,907,071 |
| `SRR835228_2.fastq.gz` | 8,643,243,326 | 1,180,908,579 | 23,260,871 |
| `SRR835228_2.fastq.gz` | 8,791,277,368 | 1,028,635,289 | 19,021,623 |
| `SRR835242_1.fastq.gz` | 3,611,468,877 | 230,863,209 | 29,727,947 |
| `SRR835242_1.fastq.gz` | 3,762,904,937 | 132,551,602 | 82,852,400 |

The MD5 of each range of `SRR835228_2.fastq.gz` as it was fetched, of the same bytes of the copy of the ranges, which was then in `fastq/`, and of the same bytes of the copy of the correction (`run-logs/compare-bytes/SRR835228_2.fastq.gz.ranges.md5.tsv`): **[ran]**

| Range | First byte (from 0) | Bytes | MD5 as fetched | MD5 of these bytes of the copy of the ranges | MD5 of these bytes of the copy of the correction | The range and the copy of the ranges the same | The two copies the same |
|---:|---:|---:|---|---|---|---|---|
| 0 | 0 | 1,225,111,380 | `f92da53c20ef0f98d6b643275e114459` | `f92da53c20ef0f98d6b643275e114459` | `f92da53c20ef0f98d6b643275e114459` | yes | yes |
| 1 | 1,225,111,380 | 1,225,111,380 | `b8736e68c1354a2c4236b4de33f7307d` | `b8736e68c1354a2c4236b4de33f7307d` | `2c295431a6b0b059e5bb100e7500be60` | yes | no |
| 2 | 2,450,222,760 | 1,225,111,380 | `55351441108fd45603a2a05da1865451` | `55351441108fd45603a2a05da1865451` | `55351441108fd45603a2a05da1865451` | yes | yes |
| 3 | 3,675,334,140 | 1,225,111,380 | `273052c082ad4777e17f8ab44b28888c` | `273052c082ad4777e17f8ab44b28888c` | `273052c082ad4777e17f8ab44b28888c` | yes | yes |
| 4 | 4,900,445,520 | 1,225,111,380 | `d2b75260dcbfbf3f9432ab0a2d51317a` | `d2b75260dcbfbf3f9432ab0a2d51317a` | `91cce48e4840351da86e2b852a12da5b` | yes | no |
| 5 | 6,125,556,900 | 1,225,111,380 | `ccadbc2ca73259af7461cb25af4c31f6` | `ccadbc2ca73259af7461cb25af4c31f6` | `ccadbc2ca73259af7461cb25af4c31f6` | yes | yes |
| 6 | 7,350,668,280 | 1,225,111,380 | `59e3478beed28edbc7c87e1fd8214a17` | `59e3478beed28edbc7c87e1fd8214a17` | `24bc35b17d43deef10abf79f6f91a467` | yes | no |
| 7 | 8,575,779,660 | 1,225,111,373 | `7d9be47223498d16907ec5c7e4596252` | `7d9be47223498d16907ec5c7e4596252` | `9d987f823c1ae9639121b92723cc0c22` | yes | no |
