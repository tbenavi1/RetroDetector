# Run 006, the review agent's draw: twelve more readings, record by record

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 10 December 2026
Asked for in: the notes of 10 December 2026, "the review agent's draw for run 006", after the review of pull request 32

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

The review agent drew twelve readings from `reads/probe50.opposed.tsv` of run 006. I chose none and changed none. This note shows the genome records and the transcript records of the twelve reads and says, for each, where the read bases lie. It changes no result of run 006, and it does not say whether a reading is a copy. Neither rule is truth. **[read]** (the notes)

## 1. What the records show, in short

- **[ran]** **The 10 readings that the stage calls `elsewhere`.** In each, one primary record holds the two central read bases and the two probes at one place of the genome, on the contig of the intron and away from it: 158 to 14,552 genome bases from the intron. The probes lie where the tables say.
- **[ran]** **In 9 of the 10, that same record also has the whole intron aligned,** with other read bases, 158 to 12,894 read bases away from the central ones. It is the only genome record of the read. So the read bases that the transcript record puts at the junction are not the read bases that lie at the intron in the genome.
- **[ran]** **In the other one (reading 9, `CG12519`), the read has 3 records.** The primary record holds the four read bases and has no base of the intron. A supplementary record has 54 of the 55 bases of the intron aligned and 1 deleted, 14,351 read bases away from the central ones.
- **[ran]** **The two readings of `CG40196`.** Two supplementary records hold the read bases, one on each side of the intron. In the read they share 5 read bases in one reading and meet without a gap in the other. In the genome, 4,670 and 4,676 bases lie between them that neither covers, at the place of the intron of 4,670 bases. The primary record of each read covers the first part of the read, has 4,665 and 4,660 bases of the intron aligned with other read bases, and has the rest of the read soft-clipped.
- **[read]** The notes take the record that has bases of the intron aligned as the record from which run 003 said `intron_present`. I did not run the script of run 003 again to see which record it read.

The twelve readings side by side: **[ran]**

| Reading | Gene | `audit_stratum` | `majority_in_run_003` | The stage | Genome records of the read | Record that holds the central read bases | Genome bases from the intron | Record with the most intron bases aligned | Intron bases aligned in it | Read bases between those and the central read bases |
|---:|---|---|---|---|---:|---|---|---|---|---:|
| 1 | `CG12047` | `NC_004354.4/other` | `intron_deleted` | `elsewhere` | 1 | 8681 (primary) | 378 after the last base | 8681 (primary) | 60 of 60 | 378 |
| 2 | `CG14205` | `NC_004354.4/parent` | `intron_present` | `elsewhere` | 1 | 13282 (primary) | 6,366 before the first base | 13282 (primary) | 103 of 103 | 6,361 |
| 3 | `CG7333` | `NT_033777.3/other` | `mapped_elsewhere` | `elsewhere` | 1 | 72274 (primary) | 12,911 after the last base | 72274 (primary) | 59 of 59 | 12,894 |
| 4 | `CG5887` | `NT_033777.3/parent` | `intron_present` | `elsewhere` | 1 | 68552 (primary) | 9,240 before the first base | 68552 (primary) | 61 of 61 | 9,242 |
| 5 | `CG10842` | `NT_033778.4/other` | `mapped_elsewhere` | `elsewhere` | 1 | 37671 (primary) | 2,235 after the last base | 37671 (primary) | 54 of 54 | 2,232 |
| 6 | `CG2060` | `NT_033778.4/parent` | `intron_present` | `elsewhere` | 1 | 36974 (primary) | 2,584 after the last base | 36974 (primary) | 60 of 60 | 2,579 |
| 7 | `CG33196` | `NT_033779.5/other` | `intron_deleted` | `elsewhere` | 1 | 20253 (primary) | 158 after the last base | 20253 (primary) | 85 of 85 | 158 |
| 8 | `CG13794` | `NT_033779.5/parent` | `intron_present` | `elsewhere` | 1 | 22168 (primary) | 3,457 after the last base | 22168 (primary) | 141 of 141 | 3,452 |
| 9 | `CG12519` | `NT_037436.4/other` | `none` | `elsewhere` | 3 | 56719 (primary) | 14,552 after the last base | 56594 (supplementary) | 54 of 55 | 14,351 |
| 10 | `CG13063` | `NT_037436.4/parent` | `intron_present` | `elsewhere` | 1 | 55000 (primary) | 879 before the first base | 55000 (primary) | 62 of 62 | 875 |
| 11 | `CG40196` | `split/split` | `intron_deleted` | `parent_without_intron` | 8 | 31692 and 32364 (both supplementary) | 1 before the first base, 6 after the last base | 32081 (primary) | 4,665 of 4,670 | 7,687 |
| 12 | `CG40196` | `split/split` | `intron_deleted` | `parent_without_intron` | 6 | 32205 and 32354 (both supplementary) | 6 before the first base, 2 after the last base | 31544 (primary) | 4,660 of 4,670 | 7,683 |

## 2. Commands, job, and deviations

- **[ran]** Commit `f0255b45516376c279d43e4085a55defdcf254f9`, the checkout of run 006, with its environment and its variables `S`, `J`, and `TX_BAM`. `git status --porcelain` printed nothing before and after.
- **[ran]** The draw is at `review/draw.tsv` in the run directory, a copy of the file that Rhyker gave me (`RetroDetector run 006 independent review draw 2026-12-10.tsv`), byte for byte (`cmp`). Its SHA-256 is `a80812335cc943a9833c121c1f7f8ec3620d0b711db742536764b0334ab1b0e0`.
- **[ran]** One Slurm job, `41695985` (`rd006_review`, `provenance/review.sbatch`): 4 cores, 8G asked, started 2026-12-10T23:08:40, wall time 00:00:38, COMPLETED, exit code 0:0.

Step 1 of the notes, as it ran: **[ran]**

```sh
python $S/show_records.py --around 80 review/draw.tsv $J genome/supporting.sam > review/draw.records.txt
```

Step 2 of the notes, as it ran: **[ran]**

```sh
tail -n +2 review/draw.tsv | cut -f4 | sort -u > review/names.txt
samtools view -N review/names.txt $TX_BAM > review/draw.transcript.sam
```

- **[ran]** `show_records.py` took the draw with its two extra columns, so no copy without them was made. It printed 12 blocks, one for each line. It took 0:14.19 and 0.12 GiB (`/usr/bin/time -v`).
- **[ran]** `draw.transcript.sam` has 438 records of the twelve reads, on all transcripts, without header lines. All 438 are secondary records with `*` for the sequence, which is why the file is small. The command took 0:05.29.

Deviations and additions: **[ran]**

1. **[ran]** **A check of the draw that the notes do not ask for.** Each of the twelve lines is a line of `reads/probe50.opposed.tsv` of run 006 in its first 20 columns. What the check printed is below.
2. **[ran]** **A helper for step 3,** `provenance/review_trace.py`. It follows read bases through CIGAR strings with the function `operations` of `show_records.py`, which it imports from the checkout and does not change. So read bases are counted as that script counts them: in the read as it was sequenced, with hard clips counted. It wrote the three tables `provenance/trace.*.tsv`. The sentences of section 4 were made from those tables by `provenance/review_md.py`, and I read each of them against `draw.records.txt`.
3. **[ran]** **The record of the line among the transcript records.** `samtools view -N` gives no record numbers. I took the twelve lines of the evidence table of run 006 with the record numbers of the draw (`provenance/trace.evidence_rows.tsv`) and marked the transcript record that has the same flag, first base, last base, and clips. Exactly one record matches for each reading.
4. **[ran]** **A SAM file is committed.** The specification of run 006 says to commit no SAM file. The notes ask for `draw.transcript.sam` by name, so it is here: 101,417 bytes, no read sequence in it.
5. **[ran]** `draw.sha256`, `names.txt`, the two `/usr/bin/time` files, and the output of the job are under `provenance/`.

```
columns of the draw: 22 of them the columns of probe50.opposed.tsv, in order: True
columns added: ['audit_stratum', 'majority_in_run_003']
lines of the draw: 12 of them lines of probe50.opposed.tsv in their first 20 columns: 12
```

## 3. The draw

`draw.tsv`, whole. The columns `gene_id` to `category` and the two columns that the review agent added first, then the other columns of the line: **[ran]**

| Reading | `gene_id` | `transcript_id` | `junction_index` | `read_name` | `class_in_run_003` | `category` | `audit_stratum` | `majority_in_run_003` |
|---:|---|---|---|---|---|---|---|---|
| 1 | `CG12047` | `lcl\|NC_004354.4_mrna_NM_001272615.2_3765` | `6` | `SRR10238607.549682` | `intron_present` | `elsewhere` | `NC_004354.4/other` | `intron_deleted` |
| 2 | `CG14205` | `lcl\|NC_004354.4_mrna_NM_134479.2_5389` | `7` | `SRR10238607.671402` | `intron_present` | `elsewhere` | `NC_004354.4/parent` | `intron_present` |
| 3 | `CG7333` | `lcl\|NT_033777.3_mrna_NM_142557.3_31230` | `2` | `SRR10238607.607054` | `intron_present` | `elsewhere` | `NT_033777.3/other` | `mapped_elsewhere` |
| 4 | `CG5887` | `lcl\|NT_033777.3_mrna_NM_144474.1_29280` | `3` | `SRR10238607.364521` | `intron_present` | `elsewhere` | `NT_033777.3/parent` | `intron_present` |
| 5 | `CG10842` | `lcl\|NT_033778.4_mrna_NM_080089.3_14224` | `6` | `SRR10238607.146189` | `intron_present` | `elsewhere` | `NT_033778.4/other` | `mapped_elsewhere` |
| 6 | `CG2060` | `lcl\|NT_033778.4_mrna_NM_057769.4_13924` | `5` | `SRR10238607.21964` | `intron_present` | `elsewhere` | `NT_033778.4/parent` | `intron_present` |
| 7 | `CG33196` | `lcl\|NT_033779.5_mrna_NM_001258947.3_7473` | `15` | `SRR10238607.877671` | `intron_present` | `elsewhere` | `NT_033779.5/other` | `intron_deleted` |
| 8 | `CG13794` | `lcl\|NT_033779.5_mrna_NM_135293.3_8570` | `5` | `SRR10238607.11000` | `intron_present` | `elsewhere` | `NT_033779.5/parent` | `intron_present` |
| 9 | `CG12519` | `lcl\|NT_037436.4_mrna_NM_001275117.1_25442` | `1` | `SRR10238607.1006255` | `intron_present` | `elsewhere` | `NT_037436.4/other` | `none` |
| 10 | `CG13063` | `lcl\|NT_037436.4_mrna_NM_140612.2_24643` | `1` | `SRR10238607.296973` | `intron_present` | `elsewhere` | `NT_037436.4/parent` | `intron_present` |
| 11 | `CG40196` | `lcl\|NT_033778.4_mrna_NM_001170411.1_12844` | `2` | `SRR10238607.480279` | `intron_present` | `parent_without_intron` | `split/split` | `intron_deleted` |
| 12 | `CG40196` | `lcl\|NT_033778.4_mrna_NM_001015168.4_12842` | `1` | `SRR10238607.257665` | `intron_present` | `parent_without_intron` | `split/split` | `intron_deleted` |

| Reading | `record_number` | `read_base_before` | `read_base_after` | `probe_before` | `probe_after` | `genome_before` | `genome_after` | `extra` | `records` | `record_before` | `record_after` | `intron_aligned` | `intron_skipped` | `explanations` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2871904 | 8231 | 8230 | 8281 | 8180 | NC_004354.4:14253263 | NC_004354.4:14253364 | 0 | 1 | 8681 | 8681 | 0 | 0 | 1 |
| 2 | 4608370 | 19799 | 19798 | 19849 | 19748 | NC_004354.4:19588222 | NC_004354.4:19588121 | 0 | 1 | 13282 | 13282 | 0 | 0 | 1 |
| 3 | 14920919 | 18413 | 18414 | 18363 | 18464 | NT_033777.3:19613987 | NT_033777.3:19614088 | 0 | 1 | 72274 | 72274 | 0 | 0 | 1 |
| 4 | 14265484 | 26171 | 26170 | 26221 | 26120 | NT_033777.3:12437024 | NT_033777.3:12437125 | 0 | 1 | 68552 | 68552 | 0 | 0 | 1 |
| 5 | 8820521 | 2834 | 2835 | 2784 | 2885 | NT_033778.4:9243689 | NT_033778.4:9243790 | 0 | 1 | 37671 | 37671 | 0 | 0 | 1 |
| 6 | 8623951 | 4038 | 4039 | 3988 | 4089 | NT_033778.4:8449140 | NT_033778.4:8449241 | 0 | 1 | 36974 | 36974 | 0 | 0 | 1 |
| 7 | 5499056 | 3279 | 3280 | 3229 | 3330 | NT_033779.5:4540655 | NT_033779.5:4540549 | 5 | 1 | 20253 | 20253 | 0 | 0 | 1 |
| 8 | 5918342 | 12848 | 12851 | 12798 | 12901 | NT_033779.5:7724625 | NT_033779.5:7724522 | 0 | 1 | 22168 | 22168 | 0 | 0 | 1 |
| 9 | 12697189 | 19484 | 19483 | 19534 | 19433 | NT_037436.4:19487212 | NT_037436.4:19487111 | 0 | 1 | 56719 | 56719 | 0 | 0 | 1 |
| 10 | 12315407 | 6453 | 6454 | 6403 | 6504 | NT_037436.4:16305830 | NT_037436.4:16305729 | 0 | 1 | 55000 | 55000 | 0 | 0 | 1 |
| 11 | 7861881 | 16414 | 16413 | 16464 | 16363 | NT_033778.4:1521387 | NT_033778.4:1516611 | 4675 | 2 | 32364 | 31692 | 1 | 0 | 1 |
| 12 | 7855182 | 20513 | 20512 | 20563 | 20462 | NT_033778.4:1521383 | NT_033778.4:1516606 | 4676 | 2 | 32354 | 32205 | 0 | 0 | 1 |

## 4. The twelve readings

How to read the tables: **[read]**

- **[read]** Read bases are counted in the read as it was sequenced, from 1, with hard-clipped bases counted, as `show_records.py` and the tables of the stage count them. A record of the reverse strand runs from high read bases to low ones.
- **[read]** `read_base_before` and `read_base_after` are the two central read bases, on the two sides of the junction in the transcript record. `probe_before` and `probe_after` are 50 read bases out from them. `genome_before` and `genome_after` of the tables are the genome bases of the probes.
- **[ran]** "Read bases aligned" of a record are its first and last read base in an `M` or `I` operation. "Intron bases aligned" are the genome bases of the intron that lie in an `M` operation of the record.
- **[read]** "The record of the line" among the transcript records is the supporting record of the evidence table, the one that `record_number` names.

### Reading 1: `CG12047`, junction 6 of `lcl|NC_004354.4_mrna_NM_001272615.2_3765`, read `SRR10238607.549682`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NC_004354.4/other`, `majority_in_run_003` `intron_deleted`, `records` 1, `record_before` 8681, `record_after` 8681, `extra` 0, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NC_004354.4:14252876-14252935`, 60 bases (`legacy.junctions.tsv`). **[read]**
- The read has 1 genome record in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 8681 | 16 | primary | reverse | `NC_004354.4:14229953-14261547` | 1 to 31,575 | 60 | 8609-8668 | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 8,231 | 8681 | `2381M` | 6288-8668 | 14252876-14255256 | `NC_004354.4:14253313` | 378 after the last base of the intron |  |  |
| `read_base_after` | 8,230 | 8681 | `2381M` | 6288-8668 | 14252876-14255256 | `NC_004354.4:14253314` | 379 after the last base of the intron |  |  |
| `probe_before` | 8,281 | 8681 | `2381M` | 6288-8668 | 14252876-14255256 | `NC_004354.4:14253263` | 328 after the last base of the intron | NC_004354.4:14253263 | yes |
| `probe_after` | 8,180 | 8681 | `2381M` | 6288-8668 | 14252876-14255256 | `NC_004354.4:14253364` | 429 after the last base of the intron | NC_004354.4:14253364 | yes |

**One record holds all four read bases:** record 8681 (primary, flag 16, reverse strand, `NC_004354.4:14229953-14261547`, read bases 1 to 31,575 of 31,575). The central read bases 8,231 and 8,230 lie at `NC_004354.4:14253313` and `NC_004354.4:14253314`. They are next to each other in the genome, inside one `2381M` operation, 378 and 379 bases after the last base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **The same record has the intron:** 60 of the 60 bases of the intron aligned, with read bases 8,609 to 8,668. Those read bases are 378 read bases away from the central read bases. No other record of the read has a base of the intron aligned. **[ran]**

The 5 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 2871904 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 2871904 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 272 | secondary | - | 1 | 5987 | 0 | no | `17768S153M1I224M1D48M66I150M1D25M135I583M70I109M77I58M1D47M162I261M1I2307M1D332M1D326M59I1359M7254S` |
| 272 | secondary | - | 3906 | 4656 | 0 | yes | `22559S15M1D324M1I5M58I406M8207S` |
| 272 | secondary | - | 4159 | 4658 | 0 | no | `22560S17M1D326M59I156M8457S` |
| 272 | secondary | - | 4338 | 5987 | 0 | no | `22612S295M1D55M66D84M126I1149M7254S` |
| 272 | secondary | - | 4397 | 5987 | 0 | no | `22797S106M59I111M126D1248M7254S` |

### Reading 2: `CG14205`, junction 7 of `lcl|NC_004354.4_mrna_NM_134479.2_5389`, read `SRR10238607.671402`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NC_004354.4/parent`, `majority_in_run_003` `intron_present`, `records` 1, `record_before` 13282, `record_after` 13282, `extra` 0, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NC_004354.4:19594538-19594640`, 103 bases (`legacy.junctions.tsv`). **[read]**
- The read has 1 genome record in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 13282 | 0 | primary | forward | `NC_004354.4:19568360-19595882` | 1 to 27,501 | 103 | 26160-26262 | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 19,799 | 13282 | `687M` | 19674-20360 | 19588047-19588733 | `NC_004354.4:19588172` | 6,366 before the first base of the intron |  |  |
| `read_base_after` | 19,798 | 13282 | `687M` | 19674-20360 | 19588047-19588733 | `NC_004354.4:19588171` | 6,367 before the first base of the intron |  |  |
| `probe_before` | 19,849 | 13282 | `687M` | 19674-20360 | 19588047-19588733 | `NC_004354.4:19588222` | 6,316 before the first base of the intron | NC_004354.4:19588222 | yes |
| `probe_after` | 19,748 | 13282 | `687M` | 19674-20360 | 19588047-19588733 | `NC_004354.4:19588121` | 6,417 before the first base of the intron | NC_004354.4:19588121 | yes |

**One record holds all four read bases:** record 13282 (primary, flag 0, forward strand, `NC_004354.4:19568360-19595882`, read bases 1 to 27,501 of 27,501). The central read bases 19,799 and 19,798 lie at `NC_004354.4:19588172` and `NC_004354.4:19588171`. They are next to each other in the genome, inside one `687M` operation, 6,366 and 6,367 bases before the first base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **The same record has the intron:** 103 of the 103 bases of the intron aligned, with read bases 26,160 to 26,262. Those read bases are 6,361 read bases away from the central read bases. No other record of the read has a base of the intron aligned. **[ran]**

The 2 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 4608370 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 4608370 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 256 | secondary | + | 1 | 2338 | 0 | no | `24232S212M1D147M71I79M1D275M70I74M64I202M71I112M91I219M68I54M1D118M103I466M65I137M1D55M1D13M1I170M332S` |
| 272 | secondary | - | 1104 | 1960 | 0 | yes | `7201S106M1I1M2D7M1I9M1D2M4D4M1I4M4I73M3D3M62I107M1I7M1I1M2D42M51I16M1I4M4I2M2D10M3I95M1D15M1I2M2D23M6D8M1I4M2I1M3I33M1D4M11D239M19341S` |

### Reading 3: `CG7333`, junction 2 of `lcl|NT_033777.3_mrna_NM_142557.3_31230`, read `SRR10238607.607054`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NT_033777.3/other`, `majority_in_run_003` `mapped_elsewhere`, `records` 1, `record_before` 72274, `record_after` 72274, `extra` 0, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_033777.3:19601068-19601126`, 59 bases (`legacy.junctions.tsv`). **[read]**
- The read has 1 genome record in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 72274 | 0 | primary | forward | `NT_033777.3:19595603-19615283` | 1 to 19,659 | 59 | 5461-5519 | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 18,413 | 72274 | `2424M` | 17236-19659 | 19612860-19615283 | `NT_033777.3:19614037` | 12,911 after the last base of the intron |  |  |
| `read_base_after` | 18,414 | 72274 | `2424M` | 17236-19659 | 19612860-19615283 | `NT_033777.3:19614038` | 12,912 after the last base of the intron |  |  |
| `probe_before` | 18,363 | 72274 | `2424M` | 17236-19659 | 19612860-19615283 | `NT_033777.3:19613987` | 12,861 after the last base of the intron | NT_033777.3:19613987 | yes |
| `probe_after` | 18,464 | 72274 | `2424M` | 17236-19659 | 19612860-19615283 | `NT_033777.3:19614088` | 12,962 after the last base of the intron | NT_033777.3:19614088 | yes |

**One record holds all four read bases:** record 72274 (primary, flag 0, forward strand, `NT_033777.3:19595603-19615283`, read bases 1 to 19,659 of 19,659). The central read bases 18,413 and 18,414 lie at `NT_033777.3:19614037` and `NT_033777.3:19614038`. They are next to each other in the genome, inside one `2424M` operation, 12,911 and 12,912 bases after the last base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **The same record has the intron:** 59 of the 59 bases of the intron aligned, with read bases 5,461 to 5,519. Those read bases are 12,894 read bases away from the central read bases. No other record of the read has a base of the intron aligned. **[ran]**

The 2 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 14920919 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 14920919 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 256 | secondary | + | 1 | 1691 | 0 | no | `5029S17M2D162M64I186M59I260M60I419M56I507M57I138M12645S` |
| 256 | secondary | + | 338 | 1497 | 0 | yes | `18381S290M58I311M1I1M1I10M2D95M55I44M1I5M1D163M1I4M1D233M5S` |

### Reading 4: `CG5887`, junction 3 of `lcl|NT_033777.3_mrna_NM_144474.1_29280`, read `SRR10238607.364521`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NT_033777.3/parent`, `majority_in_run_003` `intron_present`, `records` 1, `record_before` 68552, `record_after` 68552, `extra` 0, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_033777.3:12446315-12446375`, 61 bases (`legacy.junctions.tsv`). **[read]**
- The read has 1 genome record in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 68552 | 16 | primary | reverse | `NT_033777.3:12436186-12463250` | 1 to 27,060 | 61 | 16868-16928 | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 26,171 | 68552 | `335M` | 26120-26454 | 12436791-12437125 | `NT_033777.3:12437074` | 9,241 before the first base of the intron |  |  |
| `read_base_after` | 26,170 | 68552 | `335M` | 26120-26454 | 12436791-12437125 | `NT_033777.3:12437075` | 9,240 before the first base of the intron |  |  |
| `probe_before` | 26,221 | 68552 | `335M` | 26120-26454 | 12436791-12437125 | `NT_033777.3:12437024` | 9,291 before the first base of the intron | NT_033777.3:12437024 | yes |
| `probe_after` | 26,120 | 68552 | `335M` | 26120-26454 | 12436791-12437125 | `NT_033777.3:12437125` | 9,190 before the first base of the intron | NT_033777.3:12437125 | yes |

**One record holds all four read bases:** record 68552 (primary, flag 16, reverse strand, `NT_033777.3:12436186-12463250`, read bases 1 to 27,060 of 27,060). The central read bases 26,171 and 26,170 lie at `NT_033777.3:12437074` and `NT_033777.3:12437075`. They are next to each other in the genome, inside one `335M` operation, 9,241 and 9,240 bases before the first base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **The same record has the intron:** 61 of the 61 bases of the intron aligned, with read bases 16,868 to 16,928. Those read bases are 9,242 read bases away from the central read bases. No other record of the read has a base of the intron aligned. **[ran]**

The 3 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 14265484 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 14265484 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 272 | secondary | - | 1 | 112 | 0 | no | `3415S112M23533S` |
| 272 | secondary | - | 431 | 1949 | 0 | no | `9794S205M1D133M61I31M1I155M61I261M1D135M1D23M1D79M1D386M1D14M1D8M1I36M1D45M15631S` |
| 272 | secondary | - | 462 | 1142 | 0 | yes | `577S28M1I274M2I1M1I3M1I11M1I9M115I40M3I2M3D9M1I4M4D8M3I46M1D53M3I5M66I23M3I3M3D151M25613S` |

### Reading 5: `CG10842`, junction 6 of `lcl|NT_033778.4_mrna_NM_080089.3_14224`, read `SRR10238607.146189`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NT_033778.4/other`, `majority_in_run_003` `mapped_elsewhere`, `records` 1, `record_before` 37671, `record_after` 37671, `extra` 0, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_033778.4:9241451-9241504`, 54 bases (`legacy.junctions.tsv`). **[read]**
- The read has 1 genome record in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 37671 | 0 | primary | forward | `NT_033778.4:9240903-9258446` | 1 to 17,604 | 54 | 549-602 | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 2,834 | 37671 | `821M` | 2109-2929 | 9243014-9243834 | `NT_033778.4:9243739` | 2,235 after the last base of the intron |  |  |
| `read_base_after` | 2,835 | 37671 | `821M` | 2109-2929 | 9243014-9243834 | `NT_033778.4:9243740` | 2,236 after the last base of the intron |  |  |
| `probe_before` | 2,784 | 37671 | `821M` | 2109-2929 | 9243014-9243834 | `NT_033778.4:9243689` | 2,185 after the last base of the intron | NT_033778.4:9243689 | yes |
| `probe_after` | 2,885 | 37671 | `821M` | 2109-2929 | 9243014-9243834 | `NT_033778.4:9243790` | 2,286 after the last base of the intron | NT_033778.4:9243790 | yes |

**One record holds all four read bases:** record 37671 (primary, flag 0, forward strand, `NT_033778.4:9240903-9258446`, read bases 1 to 17,604 of 17,607). The central read bases 2,834 and 2,835 lie at `NT_033778.4:9243739` and `NT_033778.4:9243740`. They are next to each other in the genome, inside one `821M` operation, 2,235 and 2,236 bases after the last base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **The same record has the intron:** 54 of the 54 bases of the intron aligned, with read bases 549 to 602. Those read bases are 2,232 read bases away from the central read bases. No other record of the read has a base of the intron aligned. **[ran]**

The 2 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 8820521 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 8820521 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 256 | secondary | + | 624 | 1680 | 0 | no | `5S265M59I218M54I315M62I27M1D231M16371S` |
| 256 | secondary | + | 630 | 1425 | 0 | yes | `2298S230M3I2M4I3M1I4M1D2M1D14M4I1M2I2M1I7M2I2M44I3M1D216M2I7M48I5M7I14M1D20M1D53M2I2M2D202M14400S` |

### Reading 6: `CG2060`, junction 5 of `lcl|NT_033778.4_mrna_NM_057769.4_13924`, read `SRR10238607.21964`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NT_033778.4/parent`, `majority_in_run_003` `intron_present`, `records` 1, `record_before` 36974, `record_after` 36974, `extra` 0, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_033778.4:8446547-8446606`, 60 bases (`legacy.junctions.tsv`). **[read]**
- The read has 1 genome record in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 36974 | 0 | primary | forward | `NT_033778.4:8445147-8471957` | 1 to 26,793 | 60 | 1400-1459 | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 4,038 | 36974 | `3630M` | 3536-7165 | 8448688-8452317 | `NT_033778.4:8449190` | 2,584 after the last base of the intron |  |  |
| `read_base_after` | 4,039 | 36974 | `3630M` | 3536-7165 | 8448688-8452317 | `NT_033778.4:8449191` | 2,585 after the last base of the intron |  |  |
| `probe_before` | 3,988 | 36974 | `3630M` | 3536-7165 | 8448688-8452317 | `NT_033778.4:8449140` | 2,534 after the last base of the intron | NT_033778.4:8449140 | yes |
| `probe_after` | 4,089 | 36974 | `3630M` | 3536-7165 | 8448688-8452317 | `NT_033778.4:8449241` | 2,635 after the last base of the intron | NT_033778.4:8449241 | yes |

**One record holds all four read bases:** record 36974 (primary, flag 0, forward strand, `NT_033778.4:8445147-8471957`, read bases 1 to 26,793 of 26,793). The central read bases 4,038 and 4,039 lie at `NT_033778.4:8449190` and `NT_033778.4:8449191`. They are next to each other in the genome, inside one `3630M` operation, 2,584 and 2,585 bases after the last base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **The same record has the intron:** 60 of the 60 bases of the intron aligned, with read bases 1,400 to 1,459. Those read bases are 2,579 read bases away from the central read bases. No other record of the read has a base of the intron aligned. **[ran]**

The 2 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 8623951 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 8623951 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 256 | secondary | + | 219 | 1783 | 0 | no | `209S112M66I350M58I154M1D213M60I171M60I133M1D27M1I15M1D308M1D78M24778S` |
| 256 | secondary | + | 334 | 1614 | 0 | yes | `2955S347M1I5M72I157M2I5M2D3M2I5M3D147M2I2M2D39M5I2M60I163M53I4M1I303M2I3M2D56M1D4M1I26M22366S` |

### Reading 7: `CG33196`, junction 15 of `lcl|NT_033779.5_mrna_NM_001258947.3_7473`, read `SRR10238607.877671`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NT_033779.5/other`, `majority_in_run_003` `intron_deleted`, `records` 1, `record_before` 20253, `record_after` 20253, `extra` 5, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_033779.5:4540357-4540441`, 85 bases (`legacy.junctions.tsv`). **[read]**
- The read has 1 genome record in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 20253 | 16 | primary | reverse | `NT_033779.5:4514542-4543852` | 40 to 29,020 | 85 | 3438-3522 | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 3,279 | 20253 | `20M` | 3260-3279 | 4540606-4540625 | `NT_033779.5:4540606` | 165 after the last base of the intron |  |  |
| `read_base_after` | 3,280 | 20253 | `255M` | 3280-3534 | 4540345-4540599 | `NT_033779.5:4540599` | 158 after the last base of the intron |  |  |
| `probe_before` | 3,229 | 20253 | `892M` | 2367-3258 | 4540626-4541517 | `NT_033779.5:4540655` | 214 after the last base of the intron | NT_033779.5:4540655 | yes |
| `probe_after` | 3,330 | 20253 | `255M` | 3280-3534 | 4540345-4540599 | `NT_033779.5:4540549` | 108 after the last base of the intron | NT_033779.5:4540549 | yes |

**One record holds all four read bases:** record 20253 (primary, flag 16, reverse strand, `NT_033779.5:4514542-4543852`, read bases 40 to 29,020 of 29,020). The central read bases 3,279 and 3,280 lie at `NT_033779.5:4540606` and `NT_033779.5:4540599`. Between them lie 0 read bases in the read and 6 genome bases in the genome: they are in two operations, `20M` and `255M`, with a deletion of 6 genome bases between, 165 and 158 bases after the last base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **The same record has the intron:** 85 of the 85 bases of the intron aligned, with read bases 3,438 to 3,522. Those read bases are 158 read bases away from the central read bases. No other record of the read has a base of the intron aligned. **[ran]**

The 1 record of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 5499056 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 5499056 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 256 | secondary | + | 15375 | 39018 | 0 | yes | `2S137M1I591M1I1M2D1M1I113M6D284M3I328M1D280M3I13M6D174M1I110M3I317M6D893M1I21M228D284M3I179M1D445M6D399M1D63M85I43M3I13M6D430M1I267M1I521M1D4M5D602M6D402M1I572M1D611M1I99M264I1124M9I280M1184I146M60I78M132I479M1I138M299I224M119I180M253I489M62I791M1D682M1I959M66I624M63I110M1I208M293I324M198I161M1I157M63I333M66I66M1I261M228I318M394I327M66I324M198I68M1I262M1I157M1I143M57I339M66I41M1I246M1D21M339I281M1I46M77I110M1D98M1D755M1D623M120I137M1D213M1D127M1I474M1I413M1I121M1I148M1I124M1I59M1I1375M855S` |

### Reading 8: `CG13794`, junction 5 of `lcl|NT_033779.5_mrna_NM_135293.3_8570`, read `SRR10238607.11000`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NT_033779.5/parent`, `majority_in_run_003` `intron_present`, `records` 1, `record_before` 22168, `record_after` 22168, `extra` 0, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_033779.5:7720975-7721115`, 141 bases (`legacy.junctions.tsv`). **[read]**
- The read has 1 genome record in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 22168 | 16 | primary | reverse | `NT_033779.5:7715761-7737445` | 1 to 21,642 | 141 | 16303-16443 | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 12,848 | 22168 | `368M` | 12745-13112 | 7724311-7724678 | `NT_033779.5:7724575` | 3,460 after the last base of the intron |  |  |
| `read_base_after` | 12,851 | 22168 | `368M` | 12745-13112 | 7724311-7724678 | `NT_033779.5:7724572` | 3,457 after the last base of the intron |  |  |
| `probe_before` | 12,798 | 22168 | `368M` | 12745-13112 | 7724311-7724678 | `NT_033779.5:7724625` | 3,510 after the last base of the intron | NT_033779.5:7724625 | yes |
| `probe_after` | 12,901 | 22168 | `368M` | 12745-13112 | 7724311-7724678 | `NT_033779.5:7724522` | 3,407 after the last base of the intron | NT_033779.5:7724522 | yes |

**One record holds all four read bases:** record 22168 (primary, flag 16, reverse strand, `NT_033779.5:7715761-7737445`, read bases 1 to 21,642 of 21,642). The central read bases 12,848 and 12,851 lie at `NT_033779.5:7724575` and `NT_033779.5:7724572`. Between them lie 2 read bases in the read and 2 genome bases in the genome, all inside one `368M` operation, 3,460 and 3,457 bases after the last base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **The same record has the intron:** 141 of the 141 bases of the intron aligned, with read bases 16,303 to 16,443. Those read bases are 3,452 read bases away from the central read bases. No other record of the read has a base of the intron aligned. **[ran]**

The 2 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 5918342 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 5918342 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 256 | secondary | + | 1 | 2027 | 0 | no | `14599S131M1D19M1D116M1D72M202I47M1D61M1D20M55I166M56I56M1D22M2I22M187I151M1D82M1D70M1I164M141I150M157I5M1I112M1I12M94I132M1I58M1D15M58I214M1D12M1I108M4069S` |
| 256 | secondary | + | 843 | 1941 | 0 | yes | `12483S154M1I8M1D96M1D106M2I2M1I4M1I4M1I4M8I5M1I1M40I5M3I17M1D4M1I101M65I1M1I129M69I208M1I3M1I3M2D3M1I5M1D4M58I4M1I222M7810S` |

### Reading 9: `CG12519`, junction 1 of `lcl|NT_037436.4_mrna_NM_001275117.1_25442`, read `SRR10238607.1006255`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NT_037436.4/other`, `majority_in_run_003` `none`, `records` 1, `record_before` 56719, `record_after` 56719, `extra` 0, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_037436.4:19472555-19472609`, 55 bases (`legacy.junctions.tsv`). **[read]**
- The read has 3 genome records in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 56594 | 2048 | supplementary | forward | `NT_037436.4:19467463-19472896` | 1 to 5,421 | 54 | 5079-5126,5127-5132 | 1 | . |
| 56693 | 2064 | supplementary | reverse | `NT_037436.4:19472899-19475131` | 5,422 to 7,653 | 0 | . | 0 | . |
| 56719 | 0 | primary | forward | `NT_037436.4:19475167-19489984` | 7,652 to 21,831 | 0 | . | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 19,484 | 56719 | `130M` | 19414-19543 | 19487092-19487221 | `NT_037436.4:19487162` | 14,553 after the last base of the intron |  |  |
| `read_base_after` | 19,483 | 56719 | `130M` | 19414-19543 | 19487092-19487221 | `NT_037436.4:19487161` | 14,552 after the last base of the intron |  |  |
| `probe_before` | 19,534 | 56719 | `130M` | 19414-19543 | 19487092-19487221 | `NT_037436.4:19487212` | 14,603 after the last base of the intron | NT_037436.4:19487212 | yes |
| `probe_after` | 19,433 | 56719 | `130M` | 19414-19543 | 19487092-19487221 | `NT_037436.4:19487111` | 14,502 after the last base of the intron | NT_037436.4:19487111 | yes |

**One record holds all four read bases:** record 56719 (primary, flag 0, forward strand, `NT_037436.4:19475167-19489984`, read bases 7,652 to 21,831 of 21,832). The central read bases 19,484 and 19,483 lie at `NT_037436.4:19487162` and `NT_037436.4:19487161`. They are next to each other in the genome, inside one `130M` operation, 14,553 and 14,552 bases after the last base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **Another record has the intron:** record 56594 (supplementary, flag 2048, read bases 1 to 5,421) has 54 of the 55 bases of the intron aligned, with read bases 5,079 to 5,132 (1 deleted in that record). Those read bases are 14,351 read bases away from the central read bases. Record 56719 has no base of the intron aligned, and no other record has one. **[ran]**

The 8 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 12697189 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 12697189 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 256 | secondary | + | 1 | 400 | 0 | no | `5013S6M1I12M1D17M1I28M54I41M1D52M1I134M1I5M1I68M1I5M3I4M2I26M16356S` |
| 272 | secondary | - | 1 | 600 | 0 | no | `13774S18M1D45M55I45M1D110M1D41M1I3M1I15M1D41M1D123M1D99M1I6M1D10M1D36M7408S` |
| 272 | secondary | - | 1 | 571 | 0 | yes | `2289S7M4D54M1I3M2I3M4I3M2I2M1I5M3I3M1I2M2I3M9I1M1I3M2I2M2I2M2D23M2D6M1I37M2D1M1D4M7D54M5D3M6D48M15D4M6D5M1D3M3D1M2D35M1D66M1D51M15D54M1I10M19013S` |
| 256 | secondary | + | 75 | 544 | 0 | no | `18S211M27D78M1D57M1I15M1I58M3D20M21373S` |
| 272 | secondary | - | 75 | 464 | 0 | no | `17210S83M18D116M13I144M1D15M2D4M1I7M4239S` |
| 256 | secondary | + | 84 | 464 | 0 | no | `8464S74M18D42M1I71M11I1M1I74M1D100M12993S` |
| 256 | secondary | + | 85 | 280 | 0 | no | `10738S196M10898S` |
| 272 | secondary | - | 357 | 578 | 0 | no | `11721S195M2I1M2I26M9885S` |

### Reading 10: `CG13063`, junction 1 of `lcl|NT_037436.4_mrna_NM_140612.2_24643`, read `SRR10238607.296973`

- The line of the draw: run 003 `intron_present`, the stage `elsewhere`, `audit_stratum` `NT_037436.4/parent`, `majority_in_run_003` `intron_present`, `records` 1, `record_before` 55000, `record_after` 55000, `extra` 0, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_037436.4:16306659-16306720`, 62 bases (`legacy.junctions.tsv`). **[read]**
- The read has 1 genome record in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 55000 | 16 | primary | reverse | `NT_037436.4:16289448-16312236` | 1 to 22,779 | 62 | 5517-5578 | 0 | `record_before`, `record_after` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 6,453 | 55000 | `649M` | 5871-6519 | 16305714-16306362 | `NT_037436.4:16305780` | 879 before the first base of the intron |  |  |
| `read_base_after` | 6,454 | 55000 | `649M` | 5871-6519 | 16305714-16306362 | `NT_037436.4:16305779` | 880 before the first base of the intron |  |  |
| `probe_before` | 6,403 | 55000 | `649M` | 5871-6519 | 16305714-16306362 | `NT_037436.4:16305830` | 829 before the first base of the intron | NT_037436.4:16305830 | yes |
| `probe_after` | 6,504 | 55000 | `649M` | 5871-6519 | 16305714-16306362 | `NT_037436.4:16305729` | 930 before the first base of the intron | NT_037436.4:16305729 | yes |

**One record holds all four read bases:** record 55000 (primary, flag 16, reverse strand, `NT_037436.4:16289448-16312236`, read bases 1 to 22,779 of 22,779). The central read bases 6,453 and 6,454 lie at `NT_037436.4:16305780` and `NT_037436.4:16305779`. They are next to each other in the genome, inside one `649M` operation, 879 and 880 bases before the first base of the intron. The two probes lie at the genome bases that the line gives as `genome_before` and `genome_after`. **The same record has the intron:** 62 of the 62 bases of the intron aligned, with read bases 5,517 to 5,578. Those read bases are 875 read bases away from the central read bases. No other record of the read has a base of the intron aligned. **[ran]**

The 2 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 12315407 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 12315407 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 272 | secondary | - | 1 | 544 | 0 | no | `17142S58M62I392M1I94M5030S` |
| 256 | secondary | + | 48 | 416 | 0 | yes | `6441S70M1I6M1I247M3I2M2I2M1I42M15961S` |

### Reading 11: `CG40196`, junction 2 of `lcl|NT_033778.4_mrna_NM_001170411.1_12844`, read `SRR10238607.480279`

- The line of the draw: run 003 `intron_present`, the stage `parent_without_intron`, `audit_stratum` `split/split`, `majority_in_run_003` `intron_deleted`, `records` 2, `record_before` 32364, `record_after` 31692, `extra` 4675, `intron_aligned` 1, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_033778.4:1516662-1521331`, 4,670 bases (`legacy.junctions.tsv`). **[read]**
- The read has 8 genome records in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 31691 | 2048 | supplementary | forward | `NT_033778.4:1511741-1516662` | 19,412 to 24,317 | 1 | 24317-24317 | 0 | . |
| 31692 | 2048 | supplementary | forward | `NT_033778.4:1511741-1516662` | 11,708 to 16,414 | 1 | 16414-16414 | 0 | `record_after` |
| 32081 | 0 | primary | forward | `NT_033778.4:1512599-1525417` | 1 to 12,796 | 4,665 | 4061-5147,5149-5596,5597-5832,5833-7113,7114-7515,7516-8383,8384-8726 | 5 | . |
| 32364 | 2048 | supplementary | forward | `NT_033778.4:1521333-1525417` | 16,410 to 20,497 | 0 | . | 0 | `record_before` |
| 32365 | 2048 | supplementary | forward | `NT_033778.4:1521333-1522255` | 24,313 to 25,225 | 0 | . | 0 | . |
| 32494 | 2048 | supplementary | forward | `NT_033778.4:1521820-1522675` | 24,800 to 25,644 | 0 | . | 0 | . |
| 32512 | 256 | secondary | forward | `NT_033778.4:1522028-1525417` | 17,103 to 20,497 | 0 | . | 0 | . |
| 32540 | 2048 | supplementary | forward | `NT_033778.4:1522283-1525231` | 25,253 to 28,305 | 0 | . | 0 | . |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 16,414 | 32364 | `184M` | 16410-16593 | 1521333-1521516 | `NT_033778.4:1521337` | 6 after the last base of the intron |  |  |
| `read_base_after` | 16,413 | 31692 | `498M` | 15917-16414 | 1516165-1516662 | `NT_033778.4:1516661` | 1 before the first base of the intron |  |  |
| `probe_before` | 16,464 | 32364 | `184M` | 16410-16593 | 1521333-1521516 | `NT_033778.4:1521387` | 56 after the last base of the intron | NT_033778.4:1521387 | yes |
| `probe_after` | 16,363 | 31692 | `498M` | 15917-16414 | 1516165-1516662 | `NT_033778.4:1516611` | 51 before the first base of the intron | NT_033778.4:1516611 | yes |

**Two records hold the read bases.** `record_after`: record 31692 (supplementary, flag 2048, forward strand, `NT_033778.4:1511741-1516662`, read bases 11,708 to 16,414 of 28,305). It holds read base 16,413 at `NT_033778.4:1516661`, 1 before the first base of the intron, and `probe_after`. `record_before`: record 32364 (supplementary, flag 2048, forward strand, `NT_033778.4:1521333-1525417`, read bases 16,410 to 20,497 of 28,305). It holds read base 16,414 at `NT_033778.4:1521337`, 6 after the last base of the intron, and `probe_before`. **Between them.** In the read, the two records share 5 read bases (16,410 to 16,414 are aligned in both). In the genome, record 31692 ends at 1516662 and record 32364 starts at 1521333: the 4,670 genome bases 1516663 to 1521332 lie between them, and neither record covers them. The intron is 1516662 to 1521331. Both records are on the forward strand of the same contig. Record 31692 has 1 base of the intron aligned, its last one: read base 16,414 on the first base of the intron. **[ran]**

**The record with the intron:** record 32081 (primary, flag 0, forward strand, `NT_033778.4:1512599-1525417`, read bases 1 to 12,796 of 28,305) has 4,665 of the 4,670 bases of the intron aligned, with read bases 4,061 to 8,726 (5 deleted in that record). Those read bases are 7,687 read bases away from the central read bases. The read bases after 12,796 are soft-clipped in that record. Record 31691 (supplementary) has 1 base of the intron aligned, read base 24,317. **[ran]**

The other records of the read cover these read bases and genome bases: record 31691 (supplementary) read bases 19,412 to 24,317 at 1511741-1516662; record 32365 (supplementary) read bases 24,313 to 25,225 at 1521333-1522255; record 32494 (supplementary) read bases 24,800 to 25,644 at 1521820-1522675; record 32512 (secondary) read bases 17,103 to 20,497 at 1522028-1525417; record 32540 (supplementary) read bases 25,253 to 28,305 at 1522283-1525231. **[ran]**

The 4 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 7861881 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 7861881 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 272 | secondary | - | 78 | 1102 | 0 | yes | `11712S7M2D2M2D171M5D141M51I244M54I5M1D7M1D215M1D52M53I169M15422S` |
| 272 | secondary | - | 78 | 266 | 0 | no | `19394S7M2D2M2D176M8726S` |
| 272 | secondary | - | 91 | 1102 | 0 | no | `3818S171M5D141M51I94M1D51M1D97M54I282M53I169M23324S` |
| 272 | secondary | - | 267 | 1102 | 0 | no | `24245S141M51I244M54I282M53I75M1D93M3067S` |

### Reading 12: `CG40196`, junction 1 of `lcl|NT_033778.4_mrna_NM_001015168.4_12842`, read `SRR10238607.257665`

- The line of the draw: run 003 `intron_present`, the stage `parent_without_intron`, `audit_stratum` `split/split`, `majority_in_run_003` `intron_deleted`, `records` 2, `record_before` 32354, `record_after` 32205, `extra` 4676, `intron_aligned` 0, `intron_skipped` 0. **[read]**
- The intron of the junction: `NT_033778.4:1516662-1521331`, 4,670 bases (`legacy.junctions.tsv`). **[read]**
- The read has 6 genome records in `genome/supporting.sam`. **[ran]**

| Record | Flag | Kind | Strand | Genome | Read bases aligned (first to last) | Intron bases aligned | Read bases aligned to the intron | Intron bases deleted | In the line of the draw |
|---:|---:|---|---|---|---|---:|---|---:|---|
| 31544 | 0 | primary | forward | `NT_033778.4:1508518-1525417` | 1 to 16,899 | 4,660 | 8148-8191,8193-8387,8389-8524,8525-8691,8693-8723,8725-8788,8790-8796,8797-8839,8841-8998,8999-9127,9129-9313,9314-9515,9516-9714,9716-9823,9825-9842,9844-10023,10025-10358,10359-10407,10409-10687,10689-10723,10725-10788,10790-11066,11067-11960,11962-12103,12104-12291,12293-12344,12346-12483,12484-12594,12596-12647,12649-12688,12690-12710,12711-12759,12761-12829 | 10 | . |
| 31639 | 2048 | supplementary | forward | `NT_033778.4:1511741-1513754` | 15,809 to 17,814 | 0 | . | 0 | . |
| 32139 | 2048 | supplementary | forward | `NT_033778.4:1513739-1514600` | 17,799 to 18,661 | 0 | . | 0 | . |
| 32185 | 2048 | supplementary | forward | `NT_033778.4:1514820-1515161` | 18,677 to 19,018 | 0 | . | 0 | . |
| 32205 | 2048 | supplementary | forward | `NT_033778.4:1514998-1516656` | 18,855 to 20,512 | 0 | . | 0 | `record_after` |
| 32354 | 2048 | supplementary | forward | `NT_033778.4:1521333-1522255` | 20,513 to 21,423 | 0 | . | 0 | `record_before` |

The two central read bases and the two probes, each followed through the CIGAR of the record that the line names for it:

| Read base | Number | Record | Operation that holds it | Read bases of the operation | Genome bases of the operation | Genome base | Against the intron | `genome_before` or `genome_after` of the line | The same |
|---|---:|---:|---|---|---|---|---|---|---|
| `read_base_before` | 20,513 | 32354 | `21M` | 20513-20533 | 1521333-1521353 | `NT_033778.4:1521333` | 2 after the last base of the intron |  |  |
| `read_base_after` | 20,512 | 32205 | `484M` | 20029-20512 | 1516173-1516656 | `NT_033778.4:1516656` | 6 before the first base of the intron |  |  |
| `probe_before` | 20,563 | 32354 | `71M` | 20540-20610 | 1521360-1521430 | `NT_033778.4:1521383` | 52 after the last base of the intron | NT_033778.4:1521383 | yes |
| `probe_after` | 20,462 | 32205 | `484M` | 20029-20512 | 1516173-1516656 | `NT_033778.4:1516606` | 56 before the first base of the intron | NT_033778.4:1516606 | yes |

**Two records hold the read bases.** `record_after`: record 32205 (supplementary, flag 2048, forward strand, `NT_033778.4:1514998-1516656`, read bases 18,855 to 20,512 of 21,572). It holds read base 20,512 at `NT_033778.4:1516656`, 6 before the first base of the intron, and `probe_after`. `record_before`: record 32354 (supplementary, flag 2048, forward strand, `NT_033778.4:1521333-1522255`, read bases 20,513 to 21,423 of 21,572). It holds read base 20,513 at `NT_033778.4:1521333`, 2 after the last base of the intron, and `probe_before`. **Between them.** In the read, the two records meet: one ends with read base 20,512 and the other starts with read base 20,513, with no read base between them and none in both. In the genome, record 32205 ends at 1516656 and record 32354 starts at 1521333: the 4,676 genome bases 1516657 to 1521332 lie between them, and neither record covers them. The intron is 1516662 to 1521331. Both records are on the forward strand of the same contig. Neither of the two records has a base of the intron aligned. **[ran]**

**The record with the intron:** record 31544 (primary, flag 0, forward strand, `NT_033778.4:1508518-1525417`, read bases 1 to 16,899 of 21,572) has 4,660 of the 4,670 bases of the intron aligned, with read bases 8,148 to 12,829 (10 deleted in that record). Those read bases are 7,683 read bases away from the central read bases. The read bases after 16,899 are soft-clipped in that record. **[ran]**

The other records of the read cover these read bases and genome bases: record 31639 (supplementary) read bases 15,809 to 17,814 at 1511741-1513754; record 32139 (supplementary) read bases 17,799 to 18,661 at 1513739-1514600; record 32185 (supplementary) read bases 18,677 to 19,018 at 1514820-1515161. **[ran]**

The 3 records of the read on this transcript in `draw.transcript.sam`. The record of the line is the one with the flag, first base, last base, and clips of record 7855182 in the evidence table of run 006. **[ran]**

| Flag | Kind | Strand | First base on the transcript | Last base | MAPQ | Record 7855182 of the line | CIGAR |
|---:|---|---|---:|---:|---:|---|---|
| 272 | secondary | - | 1 | 1358 | 0 | yes | `614S7M1D338M1D74M1I4M1D22M6D136M51I244M53I124M1I158M53I87M1D39M1D114M19452S` |
| 272 | secondary | - | 1 | 449 | 0 | no | `8296S168M1D102M1D177M12829S` |
| 272 | secondary | - | 450 | 1358 | 0 | no | `13425S96M1D7M1D36M51I101M1D69M1D33M1D38M54I116M1I166M55I105M1D5M1D130M7084S` |

## 5. `draw.records.txt`, whole, as `show_records.py` wrote it

```
== lcl|NC_004354.4_mrna_NM_001272615.2_3765 junction 6, read SRR10238607.549682: intron NC_004354.4:14252876-14252935, read bases 8281 and 8180
  record 8681: flag 16, NC_004354.4:14229953-14261547, reverse strand, 73 operations
    330M	reference 14252545-14252874	read 8669-8998
    1D	reference 14252875-14252875	read -
    2381M	reference 14252876-14255256	read 6288-8668
== lcl|NC_004354.4_mrna_NM_134479.2_5389 junction 7, read SRR10238607.671402: intron NC_004354.4:19594538-19594640, read bases 19849 and 19748
  record 13282: flag 0, NC_004354.4:19568360-19595882, forward strand, 169 operations
    16M	reference 19588030-19588045	read 19658-19673
    1D	reference 19588046-19588046	read -
    687M	reference 19588047-19588733	read 19674-20360
    889M	reference 19594420-19595308	read 26042-26930
== lcl|NT_033777.3_mrna_NM_142557.3_31230 junction 2, read SRR10238607.607054: intron NT_033777.3:19601068-19601126, read bases 18363 and 18464
  record 72274: flag 0, NT_033777.3:19595603-19615283, forward strand, 27 operations
    1240M	reference 19600654-19601893	read 5047-6286
    2424M	reference 19612860-19615283	read 17236-19659
== lcl|NT_033777.3_mrna_NM_144474.1_29280 junction 3, read SRR10238607.364521: intron NT_033777.3:12446315-12446375, read bases 26221 and 26120
  record 68552: flag 16, NT_033777.3:12436186-12463250, reverse strand, 211 operations
    335M	reference 12436791-12437125	read 26120-26454
    1I	reference -	read 26119-26119
    81M	reference 12437126-12437206	read 26038-26118
    225M	reference 12446182-12446406	read 16837-17061
    477M	reference 12446407-12446883	read 16359-16835
== lcl|NT_033778.4_mrna_NM_080089.3_14224 junction 6, read SRR10238607.146189: intron NT_033778.4:9241451-9241504, read bases 2784 and 2885
  record 37671: flag 0, NT_033778.4:9240903-9258446, forward strand, 128 operations
    1005M	reference 9240903-9241907	read 1-1005
    821M	reference 9243014-9243834	read 2109-2929
    1D	reference 9243835-9243835	read -
    17M	reference 9243836-9243852	read 2930-2946
    1D	reference 9243853-9243853	read -
    295M	reference 9243854-9244148	read 2947-3241
== lcl|NT_033778.4_mrna_NM_057769.4_13924 junction 5, read SRR10238607.21964: intron NT_033778.4:8446547-8446606, read bases 3988 and 4089
  record 36974: flag 0, NT_033778.4:8445147-8471957, forward strand, 75 operations
    637M	reference 8446097-8446733	read 950-1586
    3630M	reference 8448688-8452317	read 3536-7165
== lcl|NT_033779.5_mrna_NM_001258947.3_7473 junction 15, read SRR10238607.877671: intron NT_033779.5:4540357-4540441, read bases 3229 and 3330
  record 20253: flag 16, NT_033779.5:4514542-4543852, reverse strand, 136 operations
    213M	reference 4540131-4540343	read 3535-3747
    1D	reference 4540344-4540344	read -
    255M	reference 4540345-4540599	read 3280-3534
    6D	reference 4540600-4540605	read -
    20M	reference 4540606-4540625	read 3260-3279
    1I	reference -	read 3259-3259
    892M	reference 4540626-4541517	read 2367-3258
== lcl|NT_033779.5_mrna_NM_135293.3_8570 junction 5, read SRR10238607.11000: intron NT_033779.5:7720975-7721115, read bases 12798 and 12901
  record 22168: flag 16, NT_033779.5:7715761-7737445, reverse strand, 187 operations
    468M	reference 7720811-7721278	read 16140-16607
    368M	reference 7724311-7724678	read 12745-13112
    1D	reference 7724679-7724679	read -
    1162M	reference 7724680-7725841	read 11583-12744
== lcl|NT_037436.4_mrna_NM_001275117.1_25442 junction 1, read SRR10238607.1006255: intron NT_037436.4:19472555-19472609, read bases 19534 and 19433
  record 56594: flag 2048, supplementary, NT_037436.4:19467463-19472896, forward strand, 126 operations
    273M	reference 19472224-19472496	read 4747-5019
    12M	reference 19472497-19472508	read 5021-5032
    1D	reference 19472509-19472509	read -
    17M	reference 19472510-19472526	read 5033-5049
    76M	reference 19472527-19472602	read 5051-5126
    1D	reference 19472603-19472603	read -
    47M	reference 19472604-19472650	read 5127-5173
    1D	reference 19472651-19472651	read -
    52M	reference 19472652-19472703	read 5174-5225
    16411H	reference -	read 5422-21832
  record 56693: flag 2064, supplementary, NT_037436.4:19472899-19475131, reverse strand, 65 operations
    14179H	reference -	read 7654-21832
  record 56719: flag 0, NT_037436.4:19475167-19489984, forward strand, 233 operations
    285M	reference 19486806-19487090	read 19129-19413
    1D	reference 19487091-19487091	read -
    130M	reference 19487092-19487221	read 19414-19543
    434D	reference 19487222-19487655	read -
    304M	reference 19487656-19487959	read 19544-19847
== lcl|NT_037436.4_mrna_NM_140612.2_24643 junction 1, read SRR10238607.296973: intron NT_037436.4:16306659-16306720, read bases 6403 and 6504
  record 55000: flag 16, NT_037436.4:16289448-16312236, reverse strand, 45 operations
    914M	reference 16304799-16305712	read 6520-7433
    1D	reference 16305713-16305713	read -
    649M	reference 16305714-16306362	read 5871-6519
    627M	reference 16306485-16307111	read 5126-5752
== lcl|NT_033778.4_mrna_NM_001170411.1_12844 junction 2, read SRR10238607.480279: intron NT_033778.4:1516662-1521331, read bases 16464 and 16363
  record 31691: flag 2048, supplementary, NT_033778.4:1511741-1516662, forward strand, 29 operations
    19411H	reference -	read 1-19411
    288M	reference 1516375-1516662	read 24030-24317
  record 31692: flag 2048, supplementary, NT_033778.4:1511741-1516662, forward strand, 33 operations
    498M	reference 1516165-1516662	read 15917-16414
    11891H	reference -	read 16415-28305
  record 32081: flag 0, NT_033778.4:1512599-1525417, forward strand, 44 operations
    1992M	reference 1515757-1517748	read 3156-5147
    911M	reference 1520989-1521899	read 8384-9294
    15509S	reference -	read 12797-28305
  record 32364: flag 2048, supplementary, NT_033778.4:1521333-1525417, forward strand, 41 operations
    16409H	reference -	read 1-16409
    184M	reference 1521333-1521516	read 16410-16593
  record 32365: flag 2048, supplementary, NT_033778.4:1521333-1522255, forward strand, 21 operations
    24312H	reference -	read 1-24312
    177M	reference 1521333-1521509	read 24313-24489
  record 32494: flag 2048, supplementary, NT_033778.4:1521820-1522675, forward strand, 27 operations
    24799H	reference -	read 1-24799
  record 32512: flag 256, secondary, NT_033778.4:1522028-1525417, forward strand, 37 operations
    17102S	reference -	read 1-17102
  record 32540: flag 2048, supplementary, NT_033778.4:1522283-1525231, forward strand, 36 operations
    25252H	reference -	read 1-25252
== lcl|NT_033778.4_mrna_NM_001015168.4_12842 junction 1, read SRR10238607.257665: intron NT_033778.4:1516662-1521331, read bases 20563 and 20462
  record 31544: flag 0, NT_033778.4:1508518-1525417, forward strand, 260 operations
    142M	reference 1516564-1516705	read 8050-8191
    195M	reference 1516706-1516900	read 8193-8387
    49M	reference 1521214-1521262	read 12711-12759
    245M	reference 1521263-1521507	read 12761-13005
    4673S	reference -	read 16900-21572
  record 31639: flag 2048, supplementary, NT_033778.4:1511741-1513754, forward strand, 33 operations
    3758H	reference -	read 17815-21572
  record 32139: flag 2048, supplementary, NT_033778.4:1513739-1514600, forward strand, 13 operations
    2911H	reference -	read 18662-21572
  record 32185: flag 2048, supplementary, NT_033778.4:1514820-1515161, forward strand, 7 operations
    2554H	reference -	read 19019-21572
  record 32205: flag 2048, supplementary, NT_033778.4:1514998-1516656, forward strand, 21 operations
    484M	reference 1516173-1516656	read 20029-20512
    1060H	reference -	read 20513-21572
  record 32354: flag 2048, supplementary, NT_033778.4:1521333-1522255, forward strand, 25 operations
    20512H	reference -	read 1-20512
    21M	reference 1521333-1521353	read 20513-20533
    1I	reference -	read 20534-20534
    5M	reference 1521354-1521358	read 20535-20539
    1D	reference 1521359-1521359	read -
    71M	reference 1521360-1521430	read 20540-20610
    1D	reference 1521431-1521431	read -
    339M	reference 1521432-1521770	read 20611-20949
```

## 6. Files

| Path in `docs/dev/run-reports/006/review/` | What it is |
|---|---|
| `review.md` | This note |
| `draw.tsv` | The draw of the review agent, unchanged |
| `draw.records.txt` | Step 1: the genome records of the twelve reads, from `show_records.py --around 80` |
| `draw.transcript.sam` | Step 2: the transcript records of the twelve reads |
| `provenance/trace.genome_records.tsv` | Every genome record of each reading: what it covers of the read and of the genome, and what it has at the intron |
| `provenance/trace.read_bases.tsv` | The four read bases of each reading in every genome record of the read |
| `provenance/trace.transcript_records.tsv` | The records of each read on the transcript of its line |
| `provenance/trace.evidence_rows.tsv` | The twelve lines of the evidence table of run 006 that the draw names |
| `provenance/review.sbatch`, `provenance/review_trace.py`, `provenance/review_md.py` | The job script and the two helpers |
| `provenance/rd006_review-41695985.out`, `.err` | The output of the job |
| `provenance/draw.sha256`, `draw.check.txt`, `names.txt`, `commit.txt`, `step1.time`, `step2.time` | Small files of the job |

`files.sha256` of `docs/dev/run-reports/006/` now lists these files too. Its 95 earlier lines are unchanged. **[ran]**

## 7. Correction of 10 December 2026, after the review of pull request 39

Sections 1 to 6 are as they were. This section was added, and one table under `provenance/` was made again. **[ran]**

- **[read]** **What was wrong.** The review agent found that `provenance/trace.transcript_records.tsv` marked 15 records with `is_the_record_of_the_line` `yes` for 12 readings (the notes of 10 December 2026, "one correction for pull request 39"). The first `review_trace.py` matched a record by flag and first base. `review_md.py` also asked for the last base and the clips, and for exactly one record. So sections 1 to 6 named the right 12 records, and the table named 3 more.
- **[ran]** **The 3 records that were wrongly marked,** by their line in the table (the header is line 1). The table has the same records in the same order in both versions:

| Reading | Line wrongly `yes` | Its transcript bases | Its record number | Longest insertion in its CIGAR | Line rightly `yes` | Its transcript bases | Its record number | Longest insertion in its CIGAR |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 22 | 1 to 600 | 12697188 | 55 | 23 | 1 to 571 | 12697189 | 9 |
| 11 | 32 | 78 to 266 | 7861882 | 0 | 31 | 78 to 1,102 | 7861881 | 54 |
| 12 | 36 | 1 to 449 | 7855183 | 0 | 35 | 1 to 1,358 | 7855182 | 53 |

- **[ran]** **One rule for both scripts,** in `provenance/review_rule.py`, which `review_trace.py` and `review_md.py` both import. The record of the line is the record with the `record_number` of the line, counted in the full transcript BAM as `retrodetector junction-evidence` counted it. That record must also have the flag, first base, last base, and clips of the line of the evidence table. Both scripts stop unless each reading has exactly one record, and `review_md.py` stops if the table marks another record than the rule finds.
- **[ran]** **The record numbers.** `samtools view $TX_BAM` was read once more and the records of the twelve reads were written with their position among all records (`provenance/draw.transcript.record_numbers.tsv`, 438 lines; the command is in `provenance/review_correction.sbatch`). Without the numbers they are the 438 records of `draw.transcript.sam`, in the same order (`cmp`). Nothing was aligned, and steps 1 and 2 were not run again.
- **[ran]** **The corrected table** marks 12 records, one for each reading. Its new column `flag_first_last_and_clips_of_the_evidence_line` is `yes` for 12 records, and they are the same 12: the record number and the four values name the same record in every reading. Four more columns are new: `record_number`, `last_base`, `left_clip`, and `right_clip`.
- **[ran]** **`trace.evidence_rows.tsv` is now written by `review_trace.py`,** which takes a line of the evidence table by record number, read, transcript, and junction together. The first version was made with an `awk` command on the login node, by the same four values, and that command was in no script of this folder. The new file is byte for byte the table of the first version.
- **[ran]** **The other two tables.** `trace.genome_records.tsv` is byte for byte the table of the first version, and `trace.read_bases.tsv` is byte for byte the table of the first version.
- **[ran]** **Sections 1 to 6** were made again by the corrected `review_md.py` from the corrected tables. They came out byte for byte as they were in the first version.
- **[ran]** **The job.** `41696863` (`rd006_review_correction`, `provenance/review_correction.sbatch`): 2 cores, 8G asked, started 2026-12-11T00:03:56. It is the second run of that script. The first run, `41696827` (started 2026-12-11T00:01:56, FAILED, exit code 1:0), wrote the tables and stopped at its last step, `review_md.py`, with a `TypeError`: my corrected script used the name `first` for two things. I changed that name and nothing else, and ran the job again into new directories. All 5 files that it wrote before that are byte for byte those of the second run. The output of both runs is under `provenance/`.
- **[ran]** **Nothing else was changed:** not the draw, not `draw.records.txt`, not `draw.transcript.sam`, and no table of run 006 outside `review/`. This section does not say whether a reading is a copy.

The first version is kept under `provenance/first-version/`. Where sections 2 and 6 name one of these paths, the file of the first job is now there: **[ran]**

| Path as sections 2 and 6 name it | Where the first version is now | What is at the old path now |
|---|---|---|
| `provenance/trace.transcript_records.tsv` | `provenance/first-version/trace.transcript_records.tsv` | The corrected table |
| `provenance/trace.evidence_rows.tsv` | `provenance/first-version/trace.evidence_rows.tsv` | The file that the corrected helper wrote |
| `provenance/trace.genome_records.tsv`, `provenance/trace.read_bases.tsv` | `provenance/first-version/`, same names | The tables that the corrected helper wrote |
| `provenance/review_trace.py`, `provenance/review_md.py` | `provenance/first-version/`, same names | The corrected helpers |
| `provenance/review.sbatch` | `provenance/first-version/review.sbatch` | Nothing. It is the script of the first job, which ran steps 1 and 2 and the first helper. The correction ran as `provenance/review_correction.sbatch` |
| `provenance/rd006_review-41695985.out`, `.err` | `provenance/first-version/`, same names | Nothing. The output of the correction is `provenance/rd006_review_correction-41696827.out`, `.err` (the first run) and `provenance/rd006_review_correction-41696863.out`, `.err` |

New files: `provenance/review_rule.py`, `provenance/review_correction.sbatch`, `provenance/draw.transcript.record_numbers.tsv`, `provenance/correction.check.txt`, and the output of the job. The small files of steps 1 and 2 (`draw.sha256`, `draw.check.txt`, `names.txt`, `commit.txt`, `step1.time`, `step2.time`) are where they were. `files.sha256` of `docs/dev/run-reports/006/` lists the files as they are now, and its 95 lines for the files outside `review/` are unchanged. **[ran]**
