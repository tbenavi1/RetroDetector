Every `bwa`, `samtools`, `retrodetector`, and `python` command, from the records of `/usr/bin/time -v` (`provenance/time/`). Two commands of one pipe run at the same time, so their wall times are not to be added: **[ran]**

| Step | Command | Record | Wall time (h:mm:ss or m:ss) | Maximum resident set size, kB | GB | Exit status |
|---|---|---|---:|---:|---:|---:|
| A | `bwa index`, transcripts | `A.bwa_index.transcripts.time` | 1:14.27 | 134,064 | 0.13 | 0 |
| A | `bwa index`, genome | `A.bwa_index.genome.time` | 1:31.37 | 212,616 | 0.20 | 0 |
| B | `bwa mem`, transcripts, 32 threads | `B.bwa_mem.transcripts.time` | 11:06.45 | 2,808,288 | 2.68 | 0 |
| B | `samtools view -F 4 -b`, in the same pipe | `B.samtools_view.transcripts.time` | 11:06.49 | 10,764 | 0.01 | 0 |
| B | `bwa mem`, genome, 32 threads | `B.bwa_mem.genome.time` | 11:13.55 | 1,608,336 | 1.53 | 0 |
| B | `samtools view -F 4 -b`, in the same pipe | `B.samtools_view.genome.time` | 11:14.00 | 4,608 | 0.00 | 0 |
| B | `samtools flagstat`, transcripts | `B.flagstat.transcripts.time` | 0:42.80 | 4,992 | 0.00 | 0 |
| B | `samtools flagstat`, genome | `B.flagstat.genome.time` | 0:48.51 | 3,456 | 0.00 | 0 |
| C | `samtools view -c -d XA`, archived | `C.count.old_xa.time` | 1:37.00 | 6,144 | 0.01 | 0 |
| C | `samtools view -c -d SA`, archived | `C.count.old_sa.time` | 1:34.51 | 6,144 | 0.01 | 0 |
| C | `samtools view -c -d XA`, new | `C.count.new_xa.time` | 1:06.61 | 4,992 | 0.00 | 0 |
| C | `samtools view -c -d SA`, new | `C.count.new_sa.time` | 1:03.93 | 4,992 | 0.00 | 0 |
| C | `samtools collate -O -u`, archived | `C.collate.archive.time` | 38:37.16 | 21,014,144 | 20.04 | 0 |
| C | `samtools view -h`, in the same pipe | `C.samtools_view.archive.time` | 38:37.16 | 12,440 | 0.01 | 0 |
| C | `tag_places.py`, archived, in the same pipe | `C.tag_places.archive.time` | 38:38.01 | 1,503,452 | 1.43 | 0 |
| C | `samtools view -h`, new | `C.samtools_view.new.time` | 31:02.50 | 10,836 | 0.01 | 0 |
| C | `tag_places.py`, new, in the same pipe | `C.tag_places.new.time` | 31:03.29 | 1,572,428 | 1.50 | 0 |
| C | `tag_audit.py` | `C.tag_audit.time` | 0:00.12 | 12,288 | 0.01 | 0 |
| D | `samtools view -h` | `D.samtools_view.time` | 8:32.88 | 10,856 | 0.01 | 0 |
| D | `retrodetector junction-evidence`, in the same pipe | `D.junction_evidence.time` | 8:32.95 | 85,632 | 0.08 | 0 |
| E | `samtools view -N` | `E.samtools_view.time` | 0:53.58 | 7,296 | 0.01 | 0 |
| E | `retrodetector genome-evidence --probe 10` | `E.genome_evidence.time` | 0:07.74 | 728,764 | 0.70 | 0 |
| F | `samtools view` | `F.samtools_view.time` | 3:11.62 | 10,368 | 0.01 | 0 |
| F | `between_genes.py distances`, in the same pipe | `F.distances.time` | 3:11.66 | 226,580 | 0.22 | 0 |
| F | `between_genes.py compare` | `F.compare.time` | 0:02.29 | 326,500 | 0.31 | 0 |
| H | `paralog_places.py`, read length 150, one core | `H.paralog_places.150.time` | 13:13.10 | 341,252 | 0.33 | 0 |
| H | `paralog_places.py`, read length 76, one core | `H.paralog_places.76.time` | 16:02.57 | 476,176 | 0.45 | 0 |
| H | `paralog_places.py`, read length 45, one core | `H.paralog_places.45.time` | 19:56.59 | 608,400 | 0.58 | 0 |

The seconds of each step of the main job (`provenance/run-logs/main.seconds.41708237.txt`). Step H ran beside it in three tasks of one core each: **[ran]**

```
step checks: 44 seconds
step A: 165 seconds
step B: 1432 seconds
step C: 4504 seconds
step D: 513 seconds
step E: 61 seconds
step F: 194 seconds
step G: 0 seconds
step left: 18 seconds
```

Bytes on scratch by folder of the run directory, from `du -sb` (`provenance/run-logs/bytes_on_scratch.txt`): **[ran]**

```
407030030	index
14683753150	bam
5344	tags
15865611	evidence
69658591	genome
3266230	compare
```
