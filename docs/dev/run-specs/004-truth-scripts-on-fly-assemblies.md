# Run specification 004: the truth-set scripts on four fly assemblies

For: the HPC implementation agent
Written by: Claude, 8 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 6 (truth sets and accuracy), and `docs/dev/truth-sets/DESIGN.md`

## Purpose

The truth set for choosing mapping settings is to come from assemblies, with no reads of the evaluated sample. Two scripts for it exist and have run on simulated genomes only: `assembly_junctions.py`, which reports where an assembly holds each annotated junction with and without its intron, and `locus_alleles.py`, which says what a second assembly holds at each such place. This is their first run on real assemblies. It answers five questions.

1. **Cost.** What do the alignments of 29,234 transcripts to a fly assembly cost with small seeds, in time, memory, and output? The simulation recommends `-k 9 -w 3` or `-k 11 -w 3`. Neither has been timed on a real genome.
2. **A control with a known answer.** On Release 6, every annotated junction lies at its own gene with its intron, at known coordinates. How often do the aligner and the script report exactly that?
3. **Candidates.** How many places hold junctions without their introns, in each assembly and with each seed setting?
4. **Matching between assemblies.** For what share of places can the other assemblies be judged at all, and why not for the rest? The simulation has no repeats, so its share says nothing.
5. **The older A4 assembly.** On a panel chosen by rule beforehand, does it hold the places of the newer A4 assembly?

This run builds no truth set and measures no accuracy. Its tables are candidates. Nothing in them has been verified, and no table is frozen here.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. Do not commit FASTA, BAM, or SAM files, or the junction row tables. They stay on cluster storage. List their paths, sizes, and checksums.
4. **Do not open any output of RetroDetector on any sample during this run**, and do not compare these tables with run 001 or run 003. The truth set has to stay independent of the calls it will score.
5. **Do not change a threshold or a setting of the two scripts**, and do not add a filter, whatever the results look like. If a result looks wrong, report it with examples. The settings are compared in a later step that Rhyker and the review agent decide on.
6. Write everything under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run004`. Read from the run 002 directory only.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification, which means after pull requests 20 and 21 are merged. **Do not start before both are merged.** Record the exact commit.
- A fresh environment with Python 3.10 or later, then `python -m pip install -e ".[dev]"` and `python -m pip install mappy==2.31`. The scripts in `docs/dev/truth-sets/` and `docs/dev/run-specs/004/` need nothing beyond the standard library. The tests and the benchmarks of step 0 need mappy.
- **minimap2 2.31**, the version whose Python module made the simulation tables. If you can only get another version, use the closest one, say so, and expect step 0 to differ.
- samtools 1.16.1 and bwa 0.7.17, the versions used so far. bwa is needed by the test suite only.

Below, `C` is the checkout, `T` is `docs/dev/truth-sets` in it, and `S` is `docs/dev/run-specs/004` in it, all as absolute paths. All other paths are relative to the run directory.

## Inputs

I could not reach NCBI from where I work. The review agent checked the four accessions in NCBI Datasets on 8 December 2026 (**read** from its review): all four are the current versions, and what it found is in the last column. Step A makes you check them again before anything else.

| Name below | Role | Accession | What the review agent found |
|---|---|---|---|
| `ref` | ISO1 Release 6, the assembly the annotation belongs to | `GCF_000001215.4` | Current. Already on scratch, under `/scratch/rranallo-benavidez/retrodetector-work/run002/work/inputs/`. Checksums are in run report 002, section 3. |
| `iso1` | ISO1, HiFi assembly of Shukla and others | `GCA_042606445.1` | Strain ISO-1, male. |
| `a4` | A4, HiFi assembly of the same study | `GCA_042606465.1` | Strain A4, male. |
| `a4old` | A4, the older assembly of Chakraborty and others | `GCA_002300595.1` | Strain A4, **female**, 144,107,024 bases in total. |

An earlier version of this table gave another length for `a4old` and said that all assemblies came from males. Both were wrong.

The annotation is the RefSeq GTF of run 002, run B: `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz`, SHA-256 `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa`. The genome is `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz`, SHA-256 `e69e907b5e87ce756236dcef93e82001cfd08f1a0ed5f22e36cbbd3a87ebc57d`.

## Steps

Use Bash, and start every job script with these lines:

```sh
set -euo pipefail
mkdir -p fa ann pilot aln rows summary places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
```

Most steps are pipelines. With `pipefail`, a failed `minimap2` or `samtools` stops the script instead of handing a shortened stream to the next command. Run every `minimap2` and every `assembly_junctions.py` command under `/usr/bin/time -v`, as written below, and record wall time and maximum resident set size. `THREADS` is the number of cores of the job. Record it, since the times mean nothing without it.

### 0. The code gives the published simulation results on the cluster

Run the tests in the checkout, and everything else from the run directory, with `C` set to the checkout. Nothing here writes into the checkout.

```sh
(cd $C && RETRODETECTOR_REQUIRE_ALIGNERS=1 python -m pytest -q)
mkdir -p step0
B=$C/docs/dev/benchmarks
python $B/truth_alignment_settings.py --seeds 11 12 13 14 15 \
    --out step0/truth_alignment_settings.junctions.tsv
python $B/truth_alignment_settings.py --chosen-only --seeds $(seq 21 70) \
    --out step0/truth_alignment_settings.later_seeds.tsv
python $B/truth_alignment_settings.py --chosen-only --seeds $(seq 71 80) \
    --out step0/truth_alignment_settings.held_out_seeds.tsv
python $B/locus_matching.py --seeds 11 12 13 14 15 $(seq 21 40) $(seq 61 100) \
    --out step0/locus_matching.places.tsv
python $B/locus_matching.py --seeds $(seq 101 110) --out step0/locus_matching.held_out_seeds.tsv
for table in truth_alignment_settings.junctions truth_alignment_settings.later_seeds \
    truth_alignment_settings.held_out_seeds locus_matching.places locus_matching.held_out_seeds; do
    if cmp -s step0/$table.tsv $B/${table%%.*}/${table#*.}.tsv; then
        echo "$table same"
    else
        echo "$table DIFFERS"
    fi
done
python $S/flank_rival_check.py step0/flank_rival
```

Expected:

- 343 passed and 3 xfailed. With the `minimap2` program on the PATH, no test is skipped.
- `same` for all five tables, which means that they came out byte for byte as committed. They took about eight minutes together on two cores when I made them.
- From `flank_rival_check.py`: two alignments with every chain kept, and one without. The locus script judges a place only when each flank lies once, and it can see a second copy only if the aligner writes it. This checks, with the program you will use, that the options of step G write a second copy of half a flank. I got that with minimap2 2.31. **Stop and report if the script exits with an error.**

If a table differs, keep both files, put the totals of both (the rows that begin with `total`) in the report, and go on. A different mappy version is the likely cause. Say which version you have.

### A. The assemblies

Before any download, get the NCBI assembly report of each of the four accessions (`datasets summary genome accession ACCESSION`, or the report files in the assembly's FTP directory). Record for each: organism, strain or isolate, sex if given, assembly name, assembly level, submitter, total length, number of sequences, and number of gaps or gap bases.

**Stop here and report if** an accession is not *Drosophila melanogaster*, if `iso1` is not strain ISO1, if `a4` or `a4old` is not strain A4, or if an accession has been replaced by a newer version. Do not pick another accession yourself.

Then download the three GenBank assemblies as genomic FASTA, verify them against NCBI's checksums, and write all four uncompressed, as `fa/ref.fa`, `fa/iso1.fa`, `fa/a4.fa`, and `fa/a4old.fa`. The locus script reads plain FASTA. For each file, report the SHA-256 checksum, the number of sequences, the total length, and the number of `N` or `n` bases. The script treats an N between two flanks as missing sequence, so the last number matters.

### B. The annotation

```sh
retrodetector prepare-annotation -g fa/ref.fa -a $GTF -o ann --prefix fly
```

`GTF` is the file named under Inputs. Verify its checksum first. Expected, from run 002, run B: 35,357 transcripts, of them 29,234 with more than one exon, 154,743 junctions, and 60,237 distinct introns. **Stop and report if these differ.**

### C. A pilot of four seed settings, on every hundredth transcript

```sh
awk '/^>/{n++} n%100==1' $TX > pilot/tx.fa
grep -c '>' pilot/tx.fa
for seeds in "15 5" "13 5" "11 3" "9 3"; do
    set -- $seeds
    name=k$1_w$2
    /usr/bin/time -v -o logs/pilot.$name.minimap2.time \
        minimap2 -a -x splice -k $1 -w $2 --eqx -P -t $THREADS fa/ref.fa pilot/tx.fa \
        | samtools view -b -o pilot/$name.bam -
    samtools view -h pilot/$name.bam \
        | /usr/bin/time -v -o logs/pilot.$name.junctions.time \
            python $T/assembly_junctions.py $J pilot/rows.$name --annotated-assembly
    python $S/junction_table_summary.py $J pilot/rows.$name.junctions.tsv pilot/summary.$name
done
```

The two scripts each write a `summary.json`, so they get two prefixes: `pilot/rows.NAME` for the junction script and `pilot/summary.NAME` for the summary script.

Expected: 293 transcripts in `pilot/tx.fa`. The summary script reports a control outcome for every junction of the table, so in a pilot most junctions are `no_row_at_gene`. That is expected here. Only the junctions of the 293 transcripts can have rows.

Report one row per setting: wall time, CPU time, maximum resident set size, records in the BAM, size of the BAM, rows of the junction table, wall time and maximum resident set size of the junction script, and from `pilot/summary.NAME.summary.json` the control outcomes and the number of candidate rows, junctions, and stretches. Then work out, for each setting, the predicted wall time and BAM size of the whole transcript set on one assembly: the pilot value times the ratio of the bases in `$TX` to the bases in `pilot/tx.fa`.

What I measured, on a made-up random genome of 140 million bases with no repeats and no gene families, on 2 threads: `-k 11 -w 3` aligned 40 transcripts in under a second, and `-k 9 -w 3` took 32 seconds for the same 40. A real genome will cost more, and I cannot say how much. That is what this step is for.

**Which settings get a full run:**

- `k11_w3` always, on all four assemblies. **Stop and report if** its predicted wall time is over 24 hours for one assembly, or its predicted BAM over 200 GB.
- `k9_w3` on all four assemblies as well, if its predicted wall time is at most 24 hours for one assembly and its predicted BAM at most 200 GB. Otherwise leave it out and say so.
- If the Slurm allocation or the free space on scratch allows less than these two limits, use what it allows, and say which limits you used.
- `k15_w5` and `k13_w5` are in the pilot for comparison only.

`SETTINGS` below is `"11 3"` and, if it qualifies, `"9 3"`.

### D. The full alignments

```sh
for seeds in "${SETTINGS[@]}"; do
    set -- $seeds
    name=k$1_w$2
    for a in $ASSEMBLIES; do
        /usr/bin/time -v -o logs/$name.$a.minimap2.time \
            minimap2 -a -x splice -k $1 -w $2 --eqx -P -t $THREADS fa/$a.fa $TX \
            | samtools view -b -o aln/$name.$a.bam -
    done
done
```

with `SETTINGS=("11 3" "9 3")` or `SETTINGS=("11 3")`. Do not sort the BAM files. The junction script needs the records in the order minimap2 wrote them.

If minimap2 runs out of memory, run it again with `-K 20M`, which makes it read the transcripts in smaller batches, and say so. Do not change any other option.

### E. Junctions with and without their introns, and the control

```sh
for seeds in "${SETTINGS[@]}"; do
    set -- $seeds
    name=k$1_w$2
    for a in $ASSEMBLIES; do
        annotated=""
        if [ $a = ref ]; then annotated="--annotated-assembly"; fi
        samtools view -h aln/$name.$a.bam \
            | /usr/bin/time -v -o logs/$name.$a.junctions.time \
                python $T/assembly_junctions.py $J rows/$name.$a $annotated
        python $S/junction_table_summary.py $J rows/$name.$a.junctions.tsv summary/$name.$a
    done
done
```

Each junction script run writes `rows/NAME.A.junctions.tsv`, `.per_junction.tsv`, and `.summary.json`. The summary script writes `summary/NAME.A.summary.json` and, for `ref`, `summary/NAME.ref.control.tsv`.

**The control is the most important number of this run.** In `summary/NAME.ref.summary.json`, every one of the 154,743 annotated junctions has one outcome at its own gene. The docstring of `junction_table_summary.py` defines them. Put the table of outcomes for each setting at the top of the report, per junction and per distinct intron, with the share of each.

I expect nearly all junctions to be `exact` or `exact_after_shift`, with `uninformative` for introns of 10 bases or fewer, and I have no number to offer. The outcomes to look at are `no_intron_at_gene`, `intron_elsewhere_in_gene`, `other_gap_at_gene`, and `no_row_at_gene`. For each of them that occurs, give the count and 20 examples from `control.tsv` with gene, transcript, junction, intron length, both exon lengths, and the rows found. Say what the examples have in common if you can see it (very short exons, very long introns, trans-spliced genes such as `mod(mdg4)`, the mitochondrial genome). Do not change anything to make them go away.

Whatever the control shows, finish the run. If fewer than 95% of the junctions are `exact`, `exact_after_shift`, or `uninformative` with `k11_w3`, say at the top of the report that the tables of steps F to H should not be relied on until that is understood.

For the candidates, report per assembly and setting, from the same summaries: rows without the intron away from the annotated gene (for the three assemblies without annotation: all rows without the intron), the junctions, transcripts, and genes they belong to, the stretches of the assembly they lie in, the stretches by identity band, and the rows by the identity of their weaker flank. A row is at the gene or away from it for itself, by its own block, contig, and strand, so one alignment can give a row of each kind. On an assembly without annotation these counts include introns lost at the gene. Step G tells those apart.

### F. Places, and the two seed settings against each other

```sh
for seeds in "${SETTINGS[@]}"; do
    set -- $seeds
    name=k$1_w$2
    for a in $ASSEMBLIES; do
        python $T/locus_alleles.py places rows/$name.$a.junctions.tsv fa/$a.fa \
            places/$name.$a --name $a
    done
done
```

Report per assembly and setting: places, flanks written, and flanks not written by reason (`contig_end` and `gap`, from the `left_flank` and `right_flank` columns of `places/NAME.A.places.tsv`). Also report the places per sequence of the assembly, for the ten sequences with the most places and for everything else together. Y-linked and unplaced sequences are not masked in this run.

If both settings ran:

```sh
for a in $ASSEMBLIES; do
    python $S/compare_places.py places/k11_w3.$a.places.tsv places/k9_w3.$a.places.tsv \
        places/k11_w3_vs_k9_w3.$a
done
```

Report the four JSON files as they are. A place that only one setting finds is a candidate and not a miss of the other setting. This run does not choose between the two.

### G. What the other assemblies hold at each place

Everything from here on uses the places of `k11_w3`.

```sh
name=k11_w3
for a in $ASSEMBLIES; do
    for b in $ASSEMBLIES; do
        minimap2 -a --eqx -x asm20 -s 100 -P -t $THREADS fa/$b.fa places/$name.$a.flanks.fa \
            > flanks/$a.on_$b.sam
    done
done
for a in $ASSEMBLIES; do
    for b in $ASSEMBLIES; do
        if [ $a = $b ]; then continue; fi
        annotation=""
        if [ $b = ref ]; then annotation="--annotation $J"; fi
        python $T/locus_alleles.py compare places/$name.$a.places.tsv alleles/$a.at_$b \
            --own-sam flanks/$a.on_$a.sam --other-sam flanks/$a.on_$b.sam \
            --source-assembly fa/$a.fa --other-assembly fa/$b.fa \
            --other-junctions rows/$name.$b.junctions.tsv \
            --other-places places/$name.$b.places.tsv $annotation
    done
done
```

That is 16 small alignments and 12 comparisons. Each comparison writes `alleles/A.at_B.alleles.tsv` and `alleles/A.at_B.summary.json`. The states and reasons are defined in the docstring of `locus_alleles.py`.

**Before you open any file with `a4old` in its name, run the first command of step H.**

Report:

1. One table with a row per comparison: places, and the number in each state (`occupied`, `empty`, `with_introns`, `unresolved`, and `unknown`).
2. One table of the reasons, per comparison, for `unresolved` and `unknown`. This is the answer to question 4. In the simulation about a third of the places are `unknown`, mostly for a flank at the end of a short contig or a flank that does not lie once. A real genome has longer contigs and many more repeats, and I have no number to offer.
3. **The two ISO1 assemblies against each other** (`ref.at_iso1` and `iso1.at_ref`). They are the same strain, so a place of one should be `occupied` in the other. List every place that is `empty` or `with_introns` there, up to 50 of each, with the row of the alleles table. Each is an assembly difference, a difference between two stocks of one strain, or an error of the scripts, and this run cannot tell which.
4. For the places of `a4`: the cross table of the state in `ref` against the state in `iso1`. The places that are `empty` in both are candidates for copies that A4 has and ISO1 lacks. Give their number. They are candidates, not truth.
5. `at_annotated_gene` for the comparisons with `ref` as the other assembly: the number of `yes`, `no`, and `.` by state. A `with_introns` place with `yes` is a candidate for an intron lost at the gene in the source assembly, or for a difference between annotation and assembly.
6. Twenty rows of each state from `a4.at_ref.alleles.tsv`, taken in the order of the file, so that the reader can see what the rows look like.

### H. The older A4 assembly, on a panel chosen by rule

```sh
python $S/panel.py choose alleles/a4.at_ref.alleles.tsv alleles/a4.at_iso1.alleles.tsv panel/a4
sha256sum panel/a4.panel.tsv
python $S/panel.py report panel/a4.panel.tsv alleles/a4.at_a4old.alleles.tsv panel/a4
```

The panel holds every place of `a4` on which the two ISO1 assemblies disagree, every place that is `unresolved` in one of them, and a sample of 100 of each kind of place on which they agree, drawn with a fixed seed. The rule and the seed are in `panel.py`, so the panel depends on nothing that anyone has looked at. Put the checksum of `panel/a4.panel.tsv` in the report.

Report `panel/a4.panel.json` and `panel/a4.panel_report.json` as they are. Every place of the panel lies in the newer A4 assembly, so `occupied` in the older one is agreement. The two assemblies share stock history. Agreement corroborates a place and does not show that the sequenced F1 inherited it.

### I. Resources

One table with a row per `minimap2` and `assembly_junctions.py` command of steps C to E, from the files in `logs/`: setting, assembly, threads, wall time, CPU time, maximum resident set size, records, and output size. Add the wall time of step G as a whole.

## Known limits of this run

- **No truth.** The control of step E is the only part with a known answer, and it covers junctions with their introns at the gene. Nothing in this run shows that a junction reported without its intron is real.
- **Thresholds are trial settings from simulation.** The simulated genomes have no repeats, no gene families, no gaps, and two haplotypes that differ by the simulated events only.
- **The rules about sequence have not met real differences between strains.** A place counts as present in the other assembly when half of its 15-base words are found where the flanks put it, together with its junctions. A site counts as empty only when no word of the place is found, the junction script has no row for it there, and the other assembly is the first one with the place left out, at a score of 0.8 or more. A copy that differs between the two assemblies by more than about 4% of bases fits neither and comes out `unresolved`. So do sites where the margins differ much. Neither case is in the simulation, and how many places end there is a result of this run.
- **Repeats beside a place leave it open.** Where an assembly holds the same sequence twice side by side and the other holds it once, either copy can be the missing one, and each of the two places is `unresolved` (`the_place_or_the_same_sequence_beside_it`). The same holds for any place whose left-out stretch can be laid beside it for about the same score. Tandem copies are not in the simulation. They are in real genomes, and the count of this reason in step G is the first measure of how often.
- **A flank lies "once" among the alignments that minimap2 writes.** With `-P` it writes every chain. It still does not write a second copy of fewer than about 250 bases, or below about 85% identity, and a place is then judged as if the flank lay once. Step 0 checks the first half of this with the program itself.
- **One annotation.** RefSeq GTF only. The Ensembl annotation and the GFF3 files of run 002 are not used.
- **Y, unplaced sequences, and heterochromatin are not masked.** The two HiFi assemblies come from males, the older A4 assembly from a female, and the evaluated F1 is female (**read**, from the review agent's check of NCBI). A place on a Y-linked sequence of `a4` or `iso1` therefore has no counterpart in `a4old`. Masks come later, with the freeze.
- **The newer A4 assembly was scaffolded against the newer ISO1 assembly** (**read**, from the design). The locus script matches by flanks on one continuous sequence and treats an N as missing, so a scaffold join does not match two places. It can still put two flanks on one sequence that the reads would not.
- **One aligner version, one species.**

## Deliverables

Open a pull request against `dev` from a branch named `hpc/004-truth-scripts-on-fly-assemblies` that adds `docs/dev/run-reports/004/` containing:

1. `004-report.md` with:
   - the control table of step E at the top
   - the commit, tool versions, the assembly reports of step A, and the checksums of every input
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - the results of steps 0 to I, including the tables asked for above
   - anything surprising
2. From step 0: the lines that the comparison of the five tables printed, the output of `flank_rival_check.py`, and both files of any table that differs. From step C: the four `pilot/summary.*.summary.json` and the four `pilot/rows.*.summary.json` files.
3. From step E: every `summary/*.summary.json`, every `rows/*.summary.json`, and the `summary/*.ref.control.tsv` files.
4. From step F: every `places/*.places.tsv`, and the `places/k11_w3_vs_k9_w3.*` files if both settings ran.
5. From step G: the twelve `alleles/*.alleles.tsv` and twelve `alleles/*.summary.json` files.
6. From step H: the four `panel/a4.*` files.
7. `files.sha256` for everything in the directory, and a table of the files left on cluster storage with path, size, and checksum: the four FASTA files, the BAM files, the junction row tables, the per-junction tables, the flank FASTA files, and the flank alignments.

Skip any single file over 5 MB, and report its size, line count, and checksum instead. The pull request must not change any tracked file outside `docs/dev/run-reports/004/`.
