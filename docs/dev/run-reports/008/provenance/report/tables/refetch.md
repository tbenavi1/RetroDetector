**`SRR835242_1.fastq.gz` of `SRR835242`, on one connection.** The attempts of the fetch from the first byte (`run-logs/refetch/SRR835242_1.fastq.gz.attempts.tsv`). Each is one `curl -C -` command, which goes on from the part that this same fetch had written: **[ran]**

| Attempt | Scheme | curl exit | Bytes of the part after it | Ended at |
|---:|---|---:|---:|---|
| 1 | HTTPS | 18 | 230,927,745 | 2026-12-11T10:46:40-07:00 |
| 2 | FTP | 18 | 853,126,529 | 2026-12-11T11:17:39-07:00 |
| 3 | HTTPS | 7 | 853,126,529 | 2026-12-11T11:18:09-07:00 |
| 4 | FTP | 0 | 3,812,604,138 | 2026-12-11T13:20:15-07:00 |

4 attempts in 9,489 seconds, ended 2026-12-11T13:20:15-07:00. The file has 3,812,604,138 bytes, and the archive's table gives 3,812,604,138: the same. **[ran]**

The file that was set aside beside the new one (`run-logs/refetch/SRR835242_1.fastq.gz.cmp.txt`: the sizes by `stat`, and what `cmp` printed, which stops at the first byte that differs and prints nothing when there is none): **[ran]**

```
+ [13:27:48] stat -c '%s bytes: %n' fastq/SRR835242_1.fastq.gz set-aside/SRR835242_1.fastq.gz.checksum_differs
3812604138 bytes: fastq/SRR835242_1.fastq.gz
3812604138 bytes: set-aside/SRR835242_1.fastq.gz.checksum_differs
+ [13:27:48] cmp fastq/SRR835242_1.fastq.gz set-aside/SRR835242_1.fastq.gz.checksum_differs
fastq/SRR835242_1.fastq.gz set-aside/SRR835242_1.fastq.gz.checksum_differs differ: char 3611468877, line 13390659
+ [13:27:58] true
```

What the `archive` command printed when it was run again for `SRR835242` after this fetch (`run-logs/refetch/SRR835242.archive.txt`): **[ran]**

```
SRR835242: verified
```

**`SRR835228_2.fastq.gz` of `SRR835228`, in 8 byte ranges at the same time.** Each range was asked for on a connection of its own (`curl -r FIRST-LAST`), and a transfer that ended early went on from the next byte that was missing. The ranges and the attempts of the first job (`run-logs/refetch-ranges/SRR835228_2.fastq.gz.ranges.tsv` and `SRR835228_2.fastq.gz.attempts.tsv`). An attempt is one `curl` command: **[ran]**

| Range | First byte | Last byte | Bytes | Attempts | How the attempts ended | Bytes after the last attempt | The whole range | First attempt ended | Last attempt ended |
|---:|---:|---:|---:|---:|---|---:|---|---|---|
| 0 | 0 | 1,225,111,379 | 1,225,111,380 | 2 | 1 by FTP with curl exit 0, 1 by HTTPS with curl exit 7 | 1,225,111,380 | yes | 13:47:32 | 14:55:05 |
| 1 | 1,225,111,380 | 2,450,222,759 | 1,225,111,380 | 100 | 49 by FTP with curl exit 56, 1 by FTP with curl exit 7, 50 by HTTPS with curl exit 7 | 0 | no | 13:47:33 | 14:21:06 |
| 2 | 2,450,222,760 | 3,675,334,139 | 1,225,111,380 | 1 | 1 by HTTPS with curl exit 0 | 1,225,111,380 | yes | 14:32:50 | 14:32:50 |
| 3 | 3,675,334,140 | 4,900,445,519 | 1,225,111,380 | 100 | 49 by FTP with curl exit 56, 1 by FTP with curl exit 7, 50 by HTTPS with curl exit 7 | 0 | no | 13:47:33 | 14:21:06 |
| 4 | 4,900,445,520 | 6,125,556,899 | 1,225,111,380 | 1 | 1 by HTTPS with curl exit 0 | 1,225,111,380 | yes | 14:32:50 | 14:32:50 |
| 5 | 6,125,556,900 | 7,350,668,279 | 1,225,111,380 | 1 | 1 by FTP with curl exit 0 | 1,225,111,380 | yes | 14:34:24 | 14:34:24 |
| 6 | 7,350,668,280 | 8,575,779,659 | 1,225,111,380 | 1 | 1 by HTTPS with curl exit 0 | 1,225,111,380 | yes | 14:35:18 | 14:35:18 |
| 7 | 8,575,779,660 | 9,800,891,032 | 1,225,111,373 | 1 | 1 by FTP with curl exit 0 | 1,225,111,373 | yes | 14:40:10 | 14:40:10 |

The first job made 207 attempts in 4,054 seconds and ended 2026-12-11T14:55:05-07:00. It did not put the file together, since not every range had its bytes. **[ran]**

The ranges that the first job gave up on after 100 attempts were asked for again by a second job, each in parts at the same time (`run-logs/refetch-ranges/SRR835228_2.fastq.gz.parts.tsv` and `SRR835228_2.fastq.gz.attempts.rest.tsv`): **[ran]**

| Range | Part | First byte | Last byte | Bytes | Attempts | How the attempts ended | Bytes after the last attempt | The whole part | First attempt ended | Last attempt ended |
|---:|---:|---:|---:|---:|---:|---|---:|---|---|---|
| 1 | 0 | 1,225,111,380 | 1,837,667,069 | 612,555,690 | 16 | 1 by FTP with curl exit 0, 7 by FTP with curl exit 56, 8 by HTTPS with curl exit 7 | 612,555,690 | yes | 14:35:25 | 15:24:12 |
| 1 | 1 | 1,837,667,070 | 2,450,222,759 | 612,555,690 | 1 | 1 by FTP with curl exit 0 | 612,555,690 | yes | 14:56:35 | 14:56:35 |
| 3 | 0 | 3,675,334,140 | 4,287,889,829 | 612,555,690 | 1 | 1 by HTTPS with curl exit 0 | 612,555,690 | yes | 14:54:38 | 14:54:38 |
| 3 | 1 | 4,287,889,830 | 4,900,445,519 | 612,555,690 | 1 | 1 by FTP with curl exit 0 | 612,555,690 | yes | 15:11:05 | 15:11:05 |

The second job made 19 attempts. When every range had its bytes it put the ranges together in their order and ended 2026-12-11T15:25:08-07:00. The file has 9,800,891,033 bytes, and the archive's table gives 9,800,891,033: the same. **[ran]**

All attempts of the two jobs by how curl ended: exit 0 (ended without an error) 10 times; exit 7 (a connection that was not made) 111 times; exit 56 (a connection that failed while receiving) 105 times. **[ran]**

The file that was set aside beside the new one (`after-second-refetch/run-logs/refetch/SRR835228_2.fastq.gz.cmp.txt`: the sizes by `stat`, and what `cmp` printed, which stops at the first byte that differs and prints nothing when there is none): **[ran]**

```
+ [15:26:48] stat -c '%s bytes: %n' fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs
9800891033 bytes: fastq/SRR835228_2.fastq.gz
9800891033 bytes: set-aside/SRR835228_2.fastq.gz.checksum_differs
+ [15:26:48] cmp fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs
fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs differ: char 1355515102, line 4923386
+ [15:26:52] true
```

What the `archive` command printed when it was run again for `SRR835228` after this fetch (`after-second-refetch/run-logs/refetch/SRR835228.archive.txt`): **[ran]**

```
SRR835228: checksum_differs SRR835228_2.fastq.gz has a004b11e5e06afc46cc5aca787f53847, and the archive 14b9557e750a8aaf75447137066538ec
```

The MD5 of each of these files: in the archive's table, in the status after the correction (`after-correction/status/RUN.json`), and in the status after the file was fetched again: **[ran]**

| Run | File | `fastq_md5` of the archive | MD5 after the correction | MD5 after the fetch from the first byte | The same as the archive's |
|---|---|---|---|---|---|
| `SRR835242` | `SRR835242_1.fastq.gz` | `b67a0fde81f30f1c68988cc10a75d421` | `b3c0c7df7d0350acbcf9427187fd8715` | `b67a0fde81f30f1c68988cc10a75d421` | yes |
| `SRR835228` | `SRR835228_2.fastq.gz` | `14b9557e750a8aaf75447137066538ec` | `6cb87c2601d1941dd8a50b7db00a0178` | `a004b11e5e06afc46cc5aca787f53847` | no |
