# The held-out test on the retrocopies of Tan et al. 2016: the result

Written by Claude on 14 December 2026, after run report 019 was merged. The run and its score are in `docs/dev/run-reports/019/`. This note states the result, where it comes from, what it does and does not say, and what follows. It changes nothing of the run.

## The result

**Among ten published events that PCR supports, in nine lines of the DGRP, eight could be assessed under the criteria that were fixed beforehand. Seven of the ten, which is seven of the eight that could be assessed, had at least ten distinct molecules with boundary-aligned support at one eligible junction.** The other assessable event had no molecule at its listed junction. The analysis measured recovery in a selected panel of positives. It did not estimate precision, sensitivity for a population, or where a copy lies.

| Event | Line | Depth at 168 Mb | Molecules at the eligible intron, primary condition | Result |
|---|---|---:|---:|---|
| T01 | 303 | 175.5 | | `not_assessable` |
| T02 | 399 | 17.5 | 18 (its two eligible introns have 18 and 14) | `found` |
| T03 | 303 | 175.5 | 22 | `found` |
| T04 | 714 | 18.8 | 107 | `found` |
| T05 | 380 | 27.1 | 48 | `found` |
| T06 | 859 | 16.5 | 20 | `found` |
| T07 | 306 | 70.3 | 15 | `found` |
| T08 | 437 | 49.1 | 80 | `found` |
| T09 | 335 | 16.2 | 0 | `zero` |
| T10 | 427 | 17.2 | | `not_assessable` |

- **Primary condition:** `aligned_5_and_boundary_aligned`, at ten molecules at one intron. Molecules of two introns are never added.
- **Beside it, fixed beforehand and never added:** the package's count (`as_now`) and `gapless_5`, each at ten, five, and two. All nine combinations give the same seven events.
- **T01 and T10 are not assessable,** as the freeze record fixed before the run. Neither is a negative. T09 is an observed zero, which is another thing.
- The exact two-sided 95% interval of 7 of 8 is 0.473 to 0.997, and of 7 of 10 it is 0.348 to 0.933. The panel is selected, two events share a line, and ten positives that were found in sequencing data of the same lines give no sensitivity for a population. Lead with the counts.

## Where it comes from

| | |
|---|---|
| The rule, version 1, as it was scored | `docs/dev/truth-sets/tan-2016/scoring-rule.md` at the commit of the run: `https://github.com/tbenavi1/RetroDetector/blob/467e0c30d86348699a39f6e1f24b6660c0370e37/docs/dev/truth-sets/tan-2016/scoring-rule.md` |
| The freeze record, signed on 13 December 2026 | `docs/dev/truth-sets/tan-2016/freeze-record.md`, with `freeze-files.sha256`, 31 files |
| R, the commit of `dev` that was reviewed (the merge of pull request 69) | `f4b58f25437ba21c6d4700536dd184456fcca8b5` |
| S, the commit of the run (the merge of pull request 70, which signed the record) | `467e0c30d86348699a39f6e1f24b6660c0370e37`, tree `7766b5b1b342d21c5478ef791229031086d41bc2` |
| The specification of the run | `docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md` |
| The report of the run (pull request 71) | `docs/dev/run-reports/019/`, merged as `6bff9f5ed4bf7710880bb4d9f92672966144b64a` |
| The score | `docs/dev/run-reports/019/score/`, five files, as `score.py` wrote them |

**The run was made once.** A job of the cluster agent that prepared the software failed before any step of the specification, and the frozen analysis was then executed one time, after Rhyker had said yes: the check of the signing, a rehearsal on development data, the nine lines, and one scoring. The review agent and I each checked the report from the folder and the repository: every checksum, the pins, the digests of every table that the scorer read, every result recomputed from the candidate introns, and the job scripts against the specification, byte for byte. We inspected the published score tables, which name only the eleven genes of the ten prespecified events. Neither reviewer opened the underlying genome-wide gene or intron tables for any line or recomputed support from reads.

## Beside the result

**Inferred, and conditional. The run decides none of this.**

1. **The three counts agree on this panel, so the panel cannot tell the rules apart.** At each of the 11 candidate introns the package's count, the primary count, and `gapless_5` are one number, the zero of T09 included. So every molecule that counts at a candidate has at least one record that passes the strictest condition. Other records of the same molecule can still be gapped, and PCR supports the event and not the exact sequence of every copy.
2. **Elsewhere in the same lines the conditions differ.** Against the package, the primary condition takes away 1.8% to 9.4% of the pairs of a supporting molecule and an intron, and 3.0% to 11.6% of the called introns, over the nine lines. `gapless_5` takes away 24.7% to 33.6% and 17.5% to 21.3%. A molecule can be at several introns. Summed over the lines, the genes that are called in a line are 764, 715, and 630 under the three conditions. These are three sets of predictions from the same samples, and none of them is a denominator for the seven events.
3. **No sharing was recorded at the candidates:** no supporting molecule at a candidate intron has a row at another gene. That does not show that the parent is the only origin.
4. **The counts are far from what depth alone predicts, both ways.** The specification wrote down, before the run, the mean number of mates over one junction for one copy on both chromosomes that is covered like the genome. The counts, which are of molecules, run from 0.16 of that (T03, 22 where 139.0 was expected, in the line with the most depth) to 7.6 times it (T04, 107 where 14.0 was expected). In line 303 the two introns of T01 have 116 and 133. The simple model does not describe these events, and the run does not say what does.
5. **T09 is not explained.** The intron of 163 bases lies between the two primers, and the annotation gives a parental product of 444 bases and a product without the intron of 281 (Table S4 has 443 and 281). Its count before the genome stage is zero, so neither the genome stage nor a condition took anything away. Under the simple model, with a mean of 9.4 mates, fewer than ten has a chance of about 54% and none has a chance of about 0.009%. With the share of the reads of line 335 that mapped to the genome (74.1%, which is 67.4% of one run and 90.5% of the other) the mean is 6.9 and none has a chance of about 0.1%, on the assumption that this share measures what can be found at a junction, which is not calibrated. Coverage, the sequence at the junction, sampling, and the state of the copy in the sequenced stock are all open.
6. **The 11 molecules at another intron of the gene of T09 are a separate observation outside the assay.** That intron is 56 bases long and begins 840 bases after the assayed one ends. It cannot stand in for the listed junction, and by itself it does not show a retrocopy.

## The follow-up on T09: run 020

Written on 15 December 2026, after run report 020 was merged as `d6ca41505faa259ebc55b18bda3a89b12279b572`. The run was made once, on 14 December 2026, from `58da2bb9fc9361034bc12d4e85f3a9e4039329e5`, and its report is `docs/dev/run-reports/020/`. Its protocol is `docs/dev/run-specs/020-the-mapped-reads-of-line-335-at-the-junction-of-t09.md`.

**This was an exploratory analysis of one gene in one line, chosen after the score was known. It is no second scoring, and the result above is unchanged.** It read the mapped records of `Dmel_CG3631` in line 335, in the mapping to the transcripts and in the mapping to the genome, and compared eligible nearby records with the sequences with and without the intron.

**The outcome is `unresolved_few_or_conflicting_spliced_readings`.** In the sentence that the protocol gives for it: "1 molecule had a spliced record and no with-intron record at the assay junction. 0 additional molecules had both."

| Molecules with one reading, in either mapping | SRR018521 | SRR018522 | Both runs |
|---|---:|---:|---:|
| `spliced` at the intron of the assay (`S`) | 1 | 0 | 1 |
| `with_intron` at the intron of the assay (`W`) | 13 | 6 | 19 |
| `spliced` at the comparator (`C`) | 4 | 6 | 10 |
| Both ways at the intron of the assay (`B`) | 0 | 0 | 0 |

**What the run says, in the wording of the review agent.** One molecule from SRR018521 met the exploratory spliced criterion at the T09 assay junction in both mappings. No molecule met both the spliced and with-intron criteria there. That molecule's spliced transcript records fell short of run 019's ten-reference-base requirement on the right (`right_short`). No transcript record passed the screen at that junction, so the genome stage had no candidate there to exclude. Run 019's observed zero stands. The scarcity of spliced evidence remains unexplained.

**The screen of run 019, applied again, gives the totals of run 019 at all six introns of the gene.** Molecules with a record on a transcript that passes the screen, in the order of the genome:

| Intron of `NT_033777.3` | Place | Passes the screen, run 020 | `molecules`, run 019 |
|---|---|---:|---:|
| `14879761-14879831` | other | 0 | no row |
| `14879766-14879831` | other | 0 | no row |
| `14880044-14880163` | other | 2 | 2 |
| `14880795-14880957` | the intron of the assay | 0 | no row |
| `14881536-14881595` | other | 5 | 5 |
| `14881797-14881852` | comparator | 11 | 11 |

A missing run 019 row means zero molecules passed the screen at that intron. This is a reapplication of the screen to the same alignments, with the helpers of the package for alignments. Equal totals are good evidence against a slip of counting. They do not show that the molecules are the same ones, and they do not rule out evidence that both counts missed. At the comparator, 10 molecules met the exploratory spliced criterion alone, 9 of those had a spliced record on a transcript that passes the screen, and 11 molecules passed the screen in all.

**What the run does not say.**

- It does not say that the line has or lacks the copy, and it does not say where reads were lost. Reads that were not mapped, and reads that the aligner placed at another gene, are outside it.
- It gives no expected coverage and no deficit. The model of the protocol counts mates, the outcome counts distinct molecules, and the model was calibrated on nothing.
- The six counts are given as they are: 0, 0, 2, 0, 5, and 11, with a step from two to none at the intron of the assay. The other introns decide nothing.
- Of the 15 molecules at the comparator that fit neither sequence, 14 are in SRR018521. This is a description. The two runs differ in size and in the share of their reads that mapped.

**How the run went.** One Slurm job, once, with no failed command. The job took its tools from the two environment folders of run 019, which the protocol does not list among what the run reads. The recorded versions agree with those of line 335 in run 019, and the review agent accepted this as a disclosed deviation. The two tables with read names stayed on the cluster and were opened by nobody. `tests/test_run_report_020.py` holds the report.

## What follows

- **The freeze is closed.** The signed record and the manifest are kept as they were signed. The working tree is no longer held to the commit of the run. `tests/test_tan_2016_freeze.py` checks that the freeze held at S, and `tests/test_run_report_019.py` holds the report.
- **The nine lines are no longer an unseen cohort.** The ten events have been evaluated. The aggregate counts of the lines have been seen and may be described, used to explain limits, or used to plan resources. **They are not used to choose a rule of the detector.** Settings are chosen on development data, and a change is evaluated on fresh data. The tables of every other gene of the nine lines are unopened, on project storage, and can stay masked for a question that is specified beforehand.
- **T09 was followed up once, as an exploratory analysis of its own, and the follow-up ends there.** Its protocol, run specification 020, was fixed before more data were opened, and its result is in the section above. The result of run 019 stays zero, and T09 stays an observed zero that is not explained. A search of the reads that were not mapped would answer another question, on one event that was chosen after the score, and it could not change the score. Independent validation comes first.
- **Precision needs new, independent truth.** No negative was scored. Unlisted genes, T09, T01, and T10 are no negatives. The review agent's design: choose the claim and the unit first. For a claim about a parent gene, draw a reproducible probability sample from all predicted pairs of a line and a gene under one locked caller, and adjudicate each with independent evidence from the matching stock, blind to the strength of support. Report confirmed, refuted, and unresolved, with bounds that count the unresolved each way.
