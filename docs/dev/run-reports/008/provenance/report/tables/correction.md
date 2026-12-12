Each file of the runs of the correction (`logs/correction/FILE.line` and `FILE.attempts.tsv`). An attempt is one `curl -C -` command, which goes on from the bytes that are there. A file gets its name when it has the bytes of the archive's table: **[ran]**

| Run | File | What the correction started from | Attempts | How the attempts ended | Bytes at the end | `fastq_bytes` of the archive | The same | Time |
|---|---|---|---:|---|---:|---:|---|---|
| `SRR835228` | `SRR835228_1.fastq.gz` | went on from a part of 538,570,752 bytes | 4 | 1 by FTP with curl exit 0, 1 by FTP with curl exit 18, 2 by HTTPS with curl exit 18 | 9,375,360,029 | 9,375,360,029 | yes | 20,426 s, ended 2026-12-11T13:17:56-07:00 |
| `SRR835228` | `SRR835228_2.fastq.gz` | went on from a part of 5,527,236,608 bytes | 3 | 1 by FTP with curl exit 18, 1 by HTTPS with curl exit 0, 1 by HTTPS with curl exit 18 | 9,800,891,033 | 9,800,891,033 | yes | 6,344 s, ended 2026-12-11T09:23:14-07:00 |
| `SRR835242` | `SRR835242_1.fastq.gz` | went on from a part of 1,082,167,745 bytes | 1 | 1 by HTTPS with curl exit 0 | 3,812,604,138 | 3,812,604,138 | yes | 3,113 s, ended 2026-12-11T08:29:23-07:00 |
| `SRR835242` | `SRR835242_2.fastq.gz` | whole since the first pass, not fetched again | . | . | 4,002,521,378 | 4,002,521,378 | yes | . |
| `SRR018591` | `SRR018591_1.fastq.gz` | from the first byte | 6 | 1 by FTP with curl exit 0, 2 by FTP with curl exit 18, 2 by HTTPS with curl exit 18, 1 by HTTPS with curl exit 7 | 761,459,931 | 761,459,931 | yes | 2,275 s, ended 2026-12-11T08:15:25-07:00 |
| `SRR018591` | `SRR018591_2.fastq.gz` | from the first byte | 2 | 1 by FTP with curl exit 0, 1 by HTTPS with curl exit 7 | 731,405,498 | 731,405,498 | yes | 1,806 s, ended 2026-12-11T08:07:36-07:00 |
| `SRR933575` | `SRR933575_1.fastq.gz` | from the first byte | 1 | 1 by HTTPS with curl exit 0 | 1,160,255,929 | 1,160,255,929 | yes | 1,377 s, ended 2026-12-11T08:00:27-07:00 |
| `SRR933575` | `SRR933575_2.fastq.gz` | whole since the first pass, not fetched again | . | . | 1,106,081,830 | 1,106,081,830 | yes | . |
| `SRR933600` | `SRR933600_1.fastq.gz` | went on from a part of 267,390,976 bytes | 2 | 1 by FTP with curl exit 0, 1 by HTTPS with curl exit 7 | 951,386,194 | 951,386,194 | yes | 1,800 s, ended 2026-12-11T08:07:29-07:00 |
| `SRR933600` | `SRR933600_2.fastq.gz` | went on from a part of 177,602,560 bytes | 2 | 1 by FTP with curl exit 0, 1 by HTTPS with curl exit 18 | 891,758,652 | 891,758,652 | yes | 1,471 s, ended 2026-12-11T08:02:00-07:00 |

All attempts by how curl ended: exit 0 (ended without an error) 8 times; exit 7 (a connection that was not made) 3 times; exit 18 (a transfer that the server closed before the end) 10 times. **[ran]**

What the `archive` command printed when it was run again for each of these runs (`logs/correction/RUN.archive.txt`): **[ran]**

```
SRR835228: checksum_differs SRR835228_2.fastq.gz has 6cb87c2601d1941dd8a50b7db00a0178, and the archive 14b9557e750a8aaf75447137066538ec
SRR835242: checksum_differs SRR835242_1.fastq.gz has b3c0c7df7d0350acbcf9427187fd8715, and the archive b67a0fde81f30f1c68988cc10a75d421
SRR018591: verified
SRR933575: verified
SRR933600: verified
```

Every file that the archive lists, with the MD5 in the status of its run after the correction (`after-correction/status/RUN.json`): **[ran]**

| Run | File | `fastq_md5` of the archive | MD5 in the status | The same | The status is of |
|---|---|---|---|---|---|
| `SRR835228` | `SRR835228_1.fastq.gz` | `19fa7aa524536a7a3d35ff7805bb9956` | `19fa7aa524536a7a3d35ff7805bb9956` | yes | the correction |
| `SRR835228` | `SRR835228_2.fastq.gz` | `14b9557e750a8aaf75447137066538ec` | `6cb87c2601d1941dd8a50b7db00a0178` | no | the correction |
| `SRR835242` | `SRR835242_1.fastq.gz` | `b67a0fde81f30f1c68988cc10a75d421` | `b3c0c7df7d0350acbcf9427187fd8715` | no | the correction |
| `SRR835242` | `SRR835242_2.fastq.gz` | `985fd94655fd13ee1d152fc073047bf3` | not taken | . | the correction |
| `SRR018521` | `SRR018521_1.fastq.gz` | `78c72df6d050623be2901dbb89bf9a45` | `78c72df6d050623be2901dbb89bf9a45` | yes | the first pass |
| `SRR018521` | `SRR018521_2.fastq.gz` | `0e675e47e332e7d41b6a6150456c0947` | `0e675e47e332e7d41b6a6150456c0947` | yes | the first pass |
| `SRR018522` | `SRR018522_1.fastq.gz` | `50c3c18f0a048dea37dab6e9343c0cad` | `50c3c18f0a048dea37dab6e9343c0cad` | yes | the first pass |
| `SRR018522` | `SRR018522_2.fastq.gz` | `0c0a08a6dbdd146e8e2dcd50c78a1817` | `0c0a08a6dbdd146e8e2dcd50c78a1817` | yes | the first pass |
| `SRR018592` | `SRR018592_1.fastq.gz` | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | yes | the first pass |
| `SRR018592` | `SRR018592_2.fastq.gz` | `9f283c167a296d17132f8a38a5fa8b68` | `9f283c167a296d17132f8a38a5fa8b68` | yes | the first pass |
| `SRR018593` | `SRR018593_1.fastq.gz` | `1ceb3c7ae240f990dc454459841caee2` | `1ceb3c7ae240f990dc454459841caee2` | yes | the first pass |
| `SRR018593` | `SRR018593_2.fastq.gz` | `3db0c51497eb94ca4bcedb34ef6c490f` | `3db0c51497eb94ca4bcedb34ef6c490f` | yes | the first pass |
| `SRR018591` | `SRR018591_1.fastq.gz` | `a1763d1a0d400eddc3699fdedfd82a66` | `a1763d1a0d400eddc3699fdedfd82a66` | yes | the correction |
| `SRR018591` | `SRR018591_2.fastq.gz` | `6f5a2cd9b08d8a22b824d2e3b84b1097` | `6f5a2cd9b08d8a22b824d2e3b84b1097` | yes | the correction |
| `SRR933575` | `SRR933575_1.fastq.gz` | `5a07f3f7025e0f63f69b31b3b46ac579` | `5a07f3f7025e0f63f69b31b3b46ac579` | yes | the correction |
| `SRR933575` | `SRR933575_2.fastq.gz` | `216468588668cb3a44e20c4f27f487c4` | `216468588668cb3a44e20c4f27f487c4` | yes | the correction |
| `SRR933577` | `SRR933577_1.fastq.gz` | `46304e58bdc81aebe25be655e3501c3f` | `46304e58bdc81aebe25be655e3501c3f` | yes | the first pass |
| `SRR933577` | `SRR933577_2.fastq.gz` | `d4c39547d85e224d2e82548793fc9e51` | `d4c39547d85e224d2e82548793fc9e51` | yes | the first pass |
| `SRR835333` | `SRR835333_1.fastq.gz` | `13e979fc384da14b01b72a0d549c9936` | `13e979fc384da14b01b72a0d549c9936` | yes | the first pass |
| `SRR835333` | `SRR835333_2.fastq.gz` | `d5e8ea931dd053ccdad5dfbbd2043d60` | `d5e8ea931dd053ccdad5dfbbd2043d60` | yes | the first pass |
| `SRR933588` | `SRR933588_1.fastq.gz` | `f840ed32a9ab36a4604caa29d4f941a6` | `f840ed32a9ab36a4604caa29d4f941a6` | yes | the first pass |
| `SRR933588` | `SRR933588_2.fastq.gz` | `5f36d3915ed1d19869092900bcf810d1` | `5f36d3915ed1d19869092900bcf810d1` | yes | the first pass |
| `SRR933600` | `SRR933600_1.fastq.gz` | `6e916c34c6f5044383ffc6f7eecd4450` | `6e916c34c6f5044383ffc6f7eecd4450` | yes | the correction |
| `SRR933600` | `SRR933600_2.fastq.gz` | `074853e3820efe9c1062ba96d7be4862` | `074853e3820efe9c1062ba96d7be4862` | yes | the correction |

The status of every run, after the first pass and after the correction: **[ran]**

| Run | `status` after the first pass | `status` after the correction | `note` after the correction | Files with a checksum | Reads without a mate (third file): records |
|---|---|---|---|---:|---:|
| `SRR835228` | `file_missing` | `checksum_differs` | SRR835228_2.fastq.gz has 6cb87c2601d1941dd8a50b7db00a0178, and the archive 14b9557e750a8aaf75447137066538ec | 2 | . |
| `SRR835242` | `file_missing` | `checksum_differs` | SRR835242_1.fastq.gz has b3c0c7df7d0350acbcf9427187fd8715, and the archive b67a0fde81f30f1c68988cc10a75d421 | 1 | . |
| `SRR018521` | `verified` | `verified` | . | 2 | 0 |
| `SRR018522` | `verified` | `verified` | . | 2 | 0 |
| `SRR018592` | `verified` | `verified` | . | 2 | 0 |
| `SRR018593` | `verified` | `verified` | . | 2 | 0 |
| `SRR018591` | `file_missing` | `verified` | . | 2 | 0 |
| `SRR933575` | `file_missing` | `verified` | . | 2 | 0 |
| `SRR933577` | `verified` | `verified` | . | 2 | 0 |
| `SRR835333` | `verified` | `verified` | . | 2 | 0 |
| `SRR933588` | `verified` | `verified` | . | 2 | 0 |
| `SRR933600` | `file_missing` | `verified` | . | 2 | 0 |

What `summarize` printed on standard error after the correction (`after-correction/run-logs/summarize.txt`): `planned and not usable: SRR835228, SRR835242`. **[ran]**
