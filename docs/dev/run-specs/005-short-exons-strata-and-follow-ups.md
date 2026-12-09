# Run specification 005: the short-exon rule, both seed settings, and what run 004 left open

For: the HPC implementation agent
Written by: Claude, 9 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 6 (truth sets and accuracy), `docs/dev/truth-sets/DESIGN.md`, and run report 004

## Purpose

Run 004 was the first run of the two truth-set scripts on real assemblies. Its review asked for a rule and for several things to be looked at before anything is frozen. The rule is in the code now: a junction next to an exon of fewer than 20 bases is set aside. This run uses the alignments that run 004 kept, so it needs no long alignment. It answers six questions.

1. **The control by exon length.** On Release 6, how many junctions are there at each length of the shorter exon, and how many come out wrong? The length of 20 was fixed from one observation and is provisional.
2. **What the rule changes.** How many places and states are left when junctions that are set aside no longer make or support a place, with `-k 11 -w 3` and with `-k 13 -w 5`, which run 004 did not carry through the matching?
3. **Which kinds of place can be judged.** By kind of gene, by the number of places of a gene, by neighbors with the same junction, and by soft-masked sequence in the flanks.
4. **Why flanks fail in their own assembly.** Run 004 said `not_unique` or `not_placed` for most places and no more.
5. **Places whose sequence is in the other assembly without a junction row.** Did the aligner not align the transcript there, or did the junction script write no row for what it saw?
6. **The introns that A4 lacks.** Are the introns of the same few lengths copies of one sequence, and do they match transposable elements?

This run builds no truth set and measures no accuracy. Nothing in its tables has been verified, and no table is frozen here. It does not choose the length for short exons, and it does not choose between the seed settings.

Not in this run, and planned for later ones: an independent check of junctions for which nothing was found, a blind sample of places that only one seed setting finds, masks for Y-linked and unplaced sequence, and the Bai et al. panel.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. Do not commit FASTA, BAM, or SAM files, or the junction row tables. They stay on cluster storage. List their paths, sizes, and checksums.
4. **Do not open any output of RetroDetector on any sample during this run**, and do not compare these tables with run 001 or run 003.
5. **Do not open anything that belongs to the curation of the Bai et al. panel**, if such a folder exists on scratch. It is the work of another agent that must stay apart from this one.
6. **Do not change a threshold or a setting of any script**, and do not add a filter, whatever the results look like. If a result looks wrong, report it with examples.
7. Write everything under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run005`. Read from the run 004 and run 002 directories only, and change nothing there.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification. Record the exact commit.
- A fresh environment with Python 3.10 or later, then `python -m pip install -e ".[dev]"` and `python -m pip install mappy==2.31`.
- minimap2 2.31 and samtools 1.16.1, as in run 004. bwa 0.7.17 is needed by the test suite only.

Below, `C` is the checkout, `T` is `docs/dev/truth-sets` in it, `S4` is `docs/dev/run-specs/004`, and `S` is `docs/dev/run-specs/005`, all as absolute paths. `R4` is `/scratch/rranallo-benavidez/retrodetector-work/run004/work`. `L` is `$C/docs/dev/run-reports/004/left-on-cluster.tsv`. All other paths are relative to the run directory.

## Inputs

| Input | Where | Check |
|---|---|---|
| The four assemblies, `ref`, `iso1`, `a4`, and `a4old` | `$R4/fa/NAME.fa` | SHA-256 as in `$L` (step A) |
| The alignments of the transcripts, for `k11_w3` and `k13_w5` | `$R4/aln/SETTING.NAME.bam` | SHA-256 as in `$L` (step A) |
| The RefSeq GTF of run 002, run B, `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz` | As in run 004 | SHA-256 `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa` |
| A library of transposable-element sequences of *D. melanogaster*, as FASTA, for step I | To be downloaded | See step I |

`GTF` is the path of the GTF, and `TE` the path of the library once step I has it.

## Steps

Use Bash, and start every job script with these lines:

```sh
set -euo pipefail
mkdir -p ann rows summary control places flanks alleles strata diagnosis recheck introns logs
ASSEMBLIES="ref iso1 a4 a4old"
SETTINGS="k11_w3 k13_w5"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
```

`THREADS` is the number of cores of the job. Record it.

### 0. The code gives the published results on the cluster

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
python $B/short_exons.py --seeds $(seq 0 39) --out step0/short_exons.by_length.tsv
for table in truth_alignment_settings.junctions truth_alignment_settings.later_seeds \
    truth_alignment_settings.held_out_seeds locus_matching.places locus_matching.held_out_seeds \
    short_exons.by_length; do
    if cmp -s step0/$table.tsv $B/${table%%.*}/${table#*.}.tsv; then
        echo "$table same"
    else
        echo "$table DIFFERS"
    fi
done
```

Expected:

- 390 passed and 3 xfailed. With the `minimap2` program on the PATH, no test is skipped.
- `same` for all six tables. They took about twelve minutes together on two cores when I made them.

If a table differs, keep both files, put the totals of both in the report, and go on. A different mappy version is the likely cause. Say which version you have.

### A. The inputs of run 004 are the files it reported

```sh
for name in $ASSEMBLIES; do
    echo "$R4/fa/$name.fa"
    for setting in $SETTINGS; do
        echo "$R4/aln/$setting.$name.bam"
    done
done > logs/inputs.txt
while read -r path; do
    expected=$(awk -F '\t' -v path="$path" '$1 == path {print $4}' $L)
    found=$(sha256sum "$path" | cut -d ' ' -f 1)
    if [ -n "$expected" ] && [ "$expected" = "$found" ]; then
        echo "$path same"
    else
        echo "$path DIFFERS"
    fi
done < logs/inputs.txt | tee logs/inputs.check.txt
```

Expected: `same` for all twelve files. **Stop and report if any line says DIFFERS.** If the paths in `$L` are written another way than `$R4/...`, say so, compare by hand, and go on only if all twelve checksums match.

### B. The annotation, with the exon lengths

```sh
retrodetector prepare-annotation -g $R4/fa/ref.fa -a $GTF -o ann --prefix fly
cmp $TX $R4/ann/fly/fly.multiexon.fa && echo "transcripts same"
cut -f 1-9 $J | cmp - $R4/ann/fly/fly.junctions.tsv && echo "junction table same in its first nine columns"
head -n 1 $J
```

Expected: 35,357 transcripts, of them 29,234 with more than one exon, 154,743 junctions, and 60,237 distinct introns, as in run 004. Both `same` lines. A header that ends with `left_exon_length` and `right_exon_length`.

**Stop and report if the transcripts differ.** The alignments of run 004 were made from that file, and the junction script now refuses alignments of transcripts whose length differs from the table.

### C. Junction rows from the kept alignments, with the current script

```sh
for setting in $SETTINGS; do
    for a in $ASSEMBLIES; do
        annotated=""
        if [ $a = ref ]; then annotated="--annotated-assembly"; fi
        samtools view -h $R4/aln/$setting.$a.bam \
            | /usr/bin/time -v -o logs/$setting.$a.junctions.time \
                python $T/assembly_junctions.py $J rows/$setting.$a $annotated
        python $S4/junction_table_summary.py $J rows/$setting.$a.junctions.tsv summary/$setting.$a
    done
done
python - <<EOF
import json
for setting in "$SETTINGS".split():
    for a in "$ASSEMBLIES".split():
        new = json.load(open(f"rows/{setting}.{a}.summary.json"))
        old = json.load(open(f"$C/docs/dev/run-reports/004/rows/{setting}.{a}.summary.json"))
        same = all(new[key] == old[key] for key in ("records", "alignments", "rows", "rows_by_state"))
        print(setting, a, "same rows as run 004" if same else "ROWS DIFFER FROM RUN 004")
        print("   set aside:", new["junctions_set_aside"], "junctions,", new["rows_set_aside"], "rows,",
              "unknown:", new["junctions_set_aside_unknown"])
        print("   rows not set aside:", new["rows_by_state_not_set_aside"])
EOF
```

Expected: `same rows as run 004` eight times. The rule adds columns and takes no row away, so the numbers of records, alignments, and rows, and the rows by state, must be those of run 004. **Stop and report if a line says DIFFER.** `unknown` must be 0 everywhere, since the junction table holds the exon lengths. The number of junctions set aside must be the same in all eight runs, since it follows from the annotation alone. Run 004 counted 664 junctions with an exon of fewer than 20 bases next to them, so I expect 664.

Report, per setting and assembly: rows by state, rows set aside, and rows not set aside by state.

The summaries of `junction_table_summary.py` count candidates with every row, as in run 004. That script is unchanged. Report its control table for `ref` as in run 004, and say that it counts junctions that are set aside as well.

### D. The control by exon length

```sh
for setting in $SETTINGS; do
    python $S/control_by_exon_length.py rows/$setting.ref.per_junction.tsv \
        summary/$setting.ref.control.tsv control/$setting.ref
done
```

**This is the most important table of this run.** Put `control/k11_w3.ref.by_cutoff.tsv` and `control/k11_w3.ref.by_length.tsv` at the top of the report, whole, for the kinds `all`, `internal`, and `terminal`. Then the same two tables for `k13_w5`.

The docstring of the script defines the columns. In short: `by_length` gives, for each range of the shorter exon, the junctions and their outcomes. `by_cutoff` gives, for each possible cutoff, how many junctions it would set aside and how many of them are not right, and how many would still count and how many of those are not right or are reported without their intron at their own gene.

From run 004 I expect about 530 of the junctions under 20 bases to be not right, and about 121 of the others. I have no number for the ranges in between, and that is what this step is for. **Do not conclude which cutoff is right.** Report the tables, and say in one paragraph what they show.

For each range from `15-19` to `30-39`, list up to 10 junctions that are not right, taken in the order of `summary/k11_w3.ref.control.tsv`, with gene, transcript, junction, the two exon lengths, the intron length, and the rows found.

### E. Places and what the other assemblies hold, for both seed settings

```sh
for setting in $SETTINGS; do
    mkdir -p flanks/$setting alleles/$setting
    for a in $ASSEMBLIES; do
        python $T/locus_alleles.py places rows/$setting.$a.junctions.tsv $R4/fa/$a.fa \
            places/$setting.$a --name $a 2> logs/$setting.$a.places.txt
        cat logs/$setting.$a.places.txt
    done
    for a in $ASSEMBLIES; do
        for b in $ASSEMBLIES; do
            minimap2 -a --eqx -x asm20 -s 100 -P -t $THREADS $R4/fa/$b.fa \
                places/$setting.$a.flanks.fa > flanks/$setting/$a.on_$b.sam
        done
    done
    for a in $ASSEMBLIES; do
        for b in $ASSEMBLIES; do
            if [ $a = $b ]; then continue; fi
            annotation=""
            if [ $b = ref ]; then annotation="--annotation $J"; fi
            python $T/locus_alleles.py compare places/$setting.$a.places.tsv \
                alleles/$setting/$a.at_$b \
                --own-sam flanks/$setting/$a.on_$a.sam --other-sam flanks/$setting/$a.on_$b.sam \
                --source-assembly $R4/fa/$a.fa --other-assembly $R4/fa/$b.fa \
                --other-junctions rows/$setting.$b.junctions.tsv \
                --other-places places/$setting.$b.places.tsv $annotation
        done
    done
done
for a in $ASSEMBLIES; do
    python $S4/compare_places.py places/k11_w3.$a.places.tsv places/k13_w5.$a.places.tsv \
        places/k11_w3_vs_k13_w5.$a
done
```

The places of run 004 were made by every row without its intron. Now only rows that are not set aside make a place, and rows that are set aside and overlap none make places of their own, which are marked. So the number of places differs from run 004, and that is expected.

Report:

1. Per setting and assembly: places, places that are set aside, and flanks written (the line each `places` command prints).
2. Per setting, one table with a row per comparison, from `alleles/SETTING/A.at_B.summary.json`: places, places set aside, and the number in each state, once for all places (`states`) and once for those that are not set aside (`states_not_set_aside`).
3. Per setting, the reasons for `unresolved` and `unknown`, per comparison.
4. For the places of `a4` that are not set aside: the cross table of the state in `ref` against the state in `iso1`, for each setting. In run 004 this table had 0 places that were `empty` in `ref` outside the five groups of genes. Say what it has now.
5. How often the two new reasons occur: `only_junctions_that_are_set_aside_in_other` and `only_set_aside_junction_rows_at_an_empty_site`, per comparison. And `introns_in_other_and_size_fits_another_transcript`.
6. The four `places/k11_w3_vs_k13_w5.*.json` files as they are.

**The run 004 counts to set this against** are in `$C/docs/dev/run-reports/004/004-report.md`. Read them from there, and say which table of that report each comparison refers to.

### F. Each place, by what makes it easy or hard to judge

```sh
for setting in $SETTINGS; do
    for a in $ASSEMBLIES; do
        others=""
        for b in $ASSEMBLIES; do
            if [ $a != $b ]; then others="$others --alleles $b=alleles/$setting/$a.at_$b.alleles.tsv"; fi
        done
        python $S/place_strata.py places/$setting.$a.places.tsv ann/fly/fly.transcripts.tsv \
            $R4/fa/$a.fa strata/$setting.$a $others
    done
done
```

Report, for `k11_w3` and for `k13_w5`:

1. `lowercase_share_of_the_assembly` for the four assemblies. **If it is 0 for an assembly, that file is not soft-masked**, and the three lowercase columns say nothing for it. Say so, and do not mask anything yourself in this run.
2. The five tables of `strata/SETTING.a4.strata.json` and of `strata/SETTING.ref.strata.json`, whole. For the other two assemblies, the table by `set_aside` and by `places_of_gene`.
3. For `a4` in `ref` and in `iso1`: of the places that are not set aside, whose genes are all `protein_coding`, and whose gene has at most 5 places, how many are in each state. This is the part of the table that a truth set for coding retrocopies would draw on. Take it from `strata/SETTING.a4.strata.tsv`, and give the command you counted with.
4. The 20 genes with the most places in each assembly, with the number of places, as in run 004.

### G. Why flanks do not lie once in their own assembly

```sh
for setting in $SETTINGS; do
    for a in $ASSEMBLIES; do
        python $S/flank_diagnosis.py places/$setting.$a.places.tsv \
            flanks/$setting/$a.on_$a.sam diagnosis/$setting.$a
    done
done
```

The script stops with an error if its answer for any flank differs from what `locus_alleles.py` says for it. **Report such an error in full. It would be a defect of one of the two scripts.**

Report the eight `diagnosis/*.flanks.json` files as they are. Then, for `k11_w3.a4`, for each outcome other than `placed_once`: 10 flanks from `diagnosis/k11_w3.a4.flanks.tsv`, in the order of the file, with every column. And say, from the same table, how the outcomes divide between places that are set aside and places that are not.

`own_place_not_among_the_alignments`, `own_alignment_too_short`, `own_alignment_identity_low`, and `own_alignment_clipped` should be rare, since a flank is a copy of its own place and should align to it in full. If they are not rare, give 10 examples of each with the flank's lowercase share from step F, and stop short of explaining them.

### H. Places whose sequence is in the other assembly without a junction row

```sh
for setting in $SETTINGS; do
    for pair in "a4 ref" "a4 iso1" "ref a4" "iso1 a4"; do
        set -- $pair
        prefix=recheck/$setting.$1.at_$2
        python $S/local_recheck.py prepare alleles/$setting/$1.at_$2.alleles.tsv \
            $R4/fa/$2.fa $TX $prefix 2> $prefix.prepare.txt
        cat $prefix.prepare.txt
        if [ $(grep -c '>' $prefix.targets.fa) -eq 0 ]; then
            echo "$prefix: no such place"
            continue
        fi
        minimap2 -a -x splice -k 11 -w 3 --eqx -P -t $THREADS $prefix.targets.fa \
            $prefix.transcripts.fa \
            | python $T/assembly_junctions.py $J $prefix.local
        python $S/local_recheck.py report $prefix.targets.tsv $prefix.local.junctions.tsv $prefix
    done
done
```

Both settings use `-k 11 -w 3` for the alignment to the stretches. The stretches are a few thousand bases each, so the seeds cost nothing here, and the question is what an alignment finds when it has only the stretch to choose from.

Report the `recheck/*.recheck.json` files as they are and the `recheck/k11_w3.a4.at_ref.recheck.tsv` table whole. In run 004, 28 places of `a4` had this reason in `ref`. **This is a diagnosis.** A place with `without_intron` here is still `unresolved` in the tables of step E, and nothing is to be changed there.

### I. The introns that A4 lacks

Get a library of transposable-element sequences of *D. melanogaster* as FASTA. In this order of preference: the canonical set of transposon sequences that FlyBase distributes, or else the *Drosophila* part of Dfam's curated library. Record the source, its version or release, the address, the date, the number of sequences, and the SHA-256. I could not reach either from where I wrote this, so I give no address. **If neither can be had, do the first half of this step and say so.**

```sh
for setting in $SETTINGS; do
    prefix=introns/$setting.a4.at_ref
    python $S/intron_sequences.py alleles/$setting/a4.at_ref.alleles.tsv $J $R4/fa/ref.fa $prefix
    if [ $(grep -c '>' $prefix.introns.fa) -eq 0 ]; then
        echo "$prefix: no intron"
        continue
    fi
    minimap2 -c --eqx -x asm20 -P -t $THREADS $prefix.introns.fa $prefix.introns.fa \
        > $prefix.each_other.paf
    python $S/paf_coverage.py $prefix.each_other.paf $prefix.introns.fa \
        $prefix.each_other.tsv --not-itself
    minimap2 -c --eqx -x asm20 -P -t $THREADS $TE $prefix.introns.fa > $prefix.elements.paf
    python $S/paf_coverage.py $prefix.elements.paf $prefix.introns.fa $prefix.elements.tsv
done
```

Run 004 found 31 places of `a4` with joined exons where `ref` has an intron, and 21 of the introns had one of three lengths. With the rule for short exons the number of places can differ.

Report `introns/k11_w3.a4.at_ref.places.tsv`, and one table with a row per intron that joins three files by the name of the intron: from `introns.tsv` the gene, length, `ends`, `repeat_before`, `repeat_after`, and `lowercase`. From `each_other.tsv` the share covered by other introns and the best one. From `elements.tsv` the share covered by elements, the best element, its share, and its identity.

Say how many introns are covered by one element for 90% or more of their length, how many by another intron, and how many by neither. **Call them by what was measured:** "covered by the sequence of element X at an identity of Y". Whether the sequence was inserted in the reference strain, and when, is not shown by this step.

### J. Resources

One table with a row per `assembly_junctions.py` command of step C, from `logs/`: wall time and maximum resident set size. Add the wall time of the flank alignments of step E as a whole, per setting.

## Known limits of this run

- **No truth.** The control of step D is the only part with a known answer, and it covers junctions with their introns at the gene.
- **The control describes one annotation on one assembly with one aligner.** A cutoff that fits the RefSeq annotation of the fly need not fit another annotation or genome. The benchmark of constructed genes in step 0 suggests that the outcome depends on the splice sites as well as on the length.
- **The alignments are those of run 004.** Nothing about the aligner is measured again.
- **A place that is set aside is still compared**, with all of its junctions, and stays in the tables. Counts for a truth set are the counts of places that are not set aside.
- **Lowercase is whatever the submitter or NCBI masked.** It is not a repeat annotation, and the four assemblies need not have been masked the same way.
- **A gene with many places** is a repeat, a gene family, or a gene with many copies, and this run does not say which.
- **The close-up of step H is another alignment than the tables.** An alignment to a stretch of a few thousand bases has nothing else to choose, so it finds more than one to a whole assembly, right and wrong.
- **Step I aligns with a preset for similar sequences.** An element that has diverged far from the library is not found.
- **Y, unplaced sequences, and heterochromatin are not masked**, as in run 004.
- Everything under "Known limits" of specification 004 still holds.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/005-short-exons-strata-and-follow-ups` that adds `docs/dev/run-reports/005/` containing:

1. `005-report.md` with:
   - the control tables of step D at the top
   - the commit, tool versions, and the checksums of every input
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - the results of steps 0 to J, including the tables asked for above
   - anything surprising
2. From step 0: the lines that the comparison of the six tables printed, and both files of any table that differs. From step A: `logs/inputs.check.txt`.
3. From step C: every `rows/*.summary.json` and `summary/*.summary.json`, and the two `summary/*.ref.control.tsv` files.
4. From step D: the six files under `control/`.
5. From step E: every `places/*.places.tsv`, the `places/k11_w3_vs_k13_w5.*` files, and under `alleles/` every `alleles.tsv` and `summary.json`.
6. From step F: every `strata/*.strata.json` and `strata/*.strata.tsv`.
7. From step G: every `diagnosis/*.flanks.json`, and `diagnosis/k11_w3.a4.flanks.tsv`.
8. From step H: every `recheck/*.targets.tsv`, `recheck/*.recheck.tsv`, and `recheck/*.recheck.json`.
9. From step I: everything under `introns/` but the PAF files, and the record of the library.
10. `files.sha256` for everything in the directory, and a table of the files left on cluster storage with path, size, and checksum.

Skip any single file over 5 MB, and report its size, line count, and checksum instead. The pull request must not change any tracked file outside `docs/dev/run-reports/005/`.
