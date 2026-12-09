# Run specification 005: the short-exon rule, both seed settings, and what run 004 left open

For: the HPC implementation agent
Written by: Claude, 9 December 2026. Revised the same day after the three reviews of pull request 25.
Plan reference: `docs/dev/PLAN.md`, Phase 6 (truth sets and accuracy), `docs/dev/truth-sets/DESIGN.md`, and run report 004

## Purpose

Run 004 was the first run of the two truth-set scripts on real assemblies. Its review asked for a rule and for several things to be looked at before anything is frozen. The rule is in the code now: a junction next to an exon of fewer than 20 bases is set aside. This run uses the alignments that run 004 kept, so it needs no long alignment. It answers six questions.

1. **The control by exon length.** On Release 6, how many junctions are there at each length of the shorter exon, and how many come out wrong? The length of 20 was fixed from one observation and is provisional.
2. **What the rule changes.** How many places and states are left when junctions that are set aside no longer make or support a place, with `-k 11 -w 3` and with `-k 13 -w 5`, which run 004 did not carry through the matching?
3. **Which kinds of place can be judged.** By kind of gene, by the number of places of a gene, by neighbors with the same junction, and by soft-masked sequence in the flanks.
4. **Why flanks fail in their own assembly.** Run 004 said `not_unique` or `not_placed` for most places and no more.
5. **Places whose sequence is in the other assembly without a junction row.** What did the alignment to the whole assembly hold there, and which requirement of the junction script kept a row from being written? And, as a second and separate question, does an alignment to that stretch alone show the junction?
6. **The introns that A4 lacks.** Are the introns of the same few lengths copies of one sequence, and do they match transposable elements? For the places of this run, and for the 31 places as run 004 listed them.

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

Below, `C` is the checkout, `T` is `docs/dev/truth-sets` in it, `S4` is `docs/dev/run-specs/004`, and `S` is `docs/dev/run-specs/005`, all as absolute paths. `R4` is `/scratch/rranallo-benavidez/retrodetector-work/run004/work`. `REP4` is `$C/docs/dev/run-reports/004`, the report of run 004 with its archived tables, and `L` is `$REP4/left-on-cluster.tsv`. All other paths are relative to the run directory.

## Inputs

| Input | Where | Check |
|---|---|---|
| The four assemblies, `ref`, `iso1`, `a4`, and `a4old` | `$R4/fa/NAME.fa` | SHA-256 as in `$L` (step A) |
| The alignments of the transcripts, for `k11_w3` and `k13_w5` | `$R4/aln/SETTING.NAME.bam` | SHA-256 as in `$L` (step A) |
| The junction rows of `ref` from run 004, for the 31 places of that run in step I | `$R4/rows/k11_w3.ref.junctions.tsv` | SHA-256 as in `$L` (step A) |
| The tables of run 004 for the places of `a4` in `ref` | `$REP4/alleles/a4.at_ref.alleles.tsv` and `$REP4/places/k11_w3.a4.places.tsv` | In the checkout |
| The RefSeq GTF of run 002, run B, `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz` | As in run 004 | SHA-256 `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa` (step B) |
| A library of transposable-element sequences of *D. melanogaster*, as FASTA, for step I | To be downloaded | See step I |

`GTF` is the path of the GTF. `TE` is the path of the library once step I has it, and stays empty if no library can be had.

## Steps

Use Bash, and start every job script with these lines:

```sh
set -euo pipefail
mkdir -p ann rows summary control places flanks alleles strata diagnosis recheck introns logs
ASSEMBLIES="ref iso1 a4 a4old"
SETTINGS="k11_w3 k13_w5"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
TE=${TE:-}
```

`THREADS` is the number of cores of the job. Record it.

**A check that fails ends the script.** Steps A, B, and C compare the inputs with run 004 and exit with an error when they differ. The scripts of steps D, G, H, and I exit with an error when two of their tables contradict each other. Those of steps H and I write what they found first, so that it can be looked at. Do not take an `exit` line out, and do not go on past one. Report what was printed.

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

- 412 passed and 3 xfailed. With the `minimap2` program on the PATH, no test is skipped.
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
echo "$R4/rows/k11_w3.ref.junctions.tsv" >> logs/inputs.txt
while read -r path; do
    expected=$(awk -F '\t' -v path="$path" '$1 == path {print $4}' $L)
    found=$(sha256sum "$path" | cut -d ' ' -f 1)
    if [ -n "$expected" ] && [ "$expected" = "$found" ]; then
        echo "$path same"
    else
        echo "$path DIFFERS"
    fi
done < logs/inputs.txt | tee logs/inputs.check.txt
if grep -q DIFFERS logs/inputs.check.txt; then
    echo "an input is not the file that run 004 reported" >&2
    exit 1
fi
```

Expected: `same` for all thirteen files. **The script stops if any line says DIFFERS. Report it.** If the paths in `$L` are written another way than `$R4/...`, say so, compare by hand, and go on only if all thirteen checksums match.

### B. The annotation, with the exon lengths

```sh
echo "3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa  $GTF" | sha256sum -c -
retrodetector prepare-annotation -g $R4/fa/ref.fa -a $GTF -o ann --prefix fly
if ! cmp $TX $R4/ann/fly/fly.multiexon.fa; then
    echo "the transcripts are not those of run 004" >&2
    exit 1
fi
echo "transcripts same"
if ! cut -f 1-9 $J | cmp - $R4/ann/fly/fly.junctions.tsv; then
    echo "the junction table differs from that of run 004 in its first nine columns" >&2
    exit 1
fi
echo "junction table same in its first nine columns"
head -n 1 $J
```

Expected: `OK` for the GTF. 35,357 transcripts, of them 29,234 with more than one exon, 154,743 junctions, and 60,237 distinct introns, as in run 004. Both `same` lines. A header that ends with `left_exon_length` and `right_exon_length`.

**The script stops if the GTF, the transcripts, or the junction table differ. Report it.** The alignments of run 004 were made from that transcript file, and the junction script refuses alignments of transcripts whose length differs from the table. The exon lengths and the kinds of gene that this run counts by come from the GTF, so its checksum is checked before anything is built from it. (The first version of this specification wrote the two comparisons as `cmp ... && echo ...`. Under `set -e` a failing `cmp` in such a list does not end the script, as the reviewer showed.)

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
import json, sys
differ = 0
for setting in "$SETTINGS".split():
    for a in "$ASSEMBLIES".split():
        new = json.load(open(f"rows/{setting}.{a}.summary.json"))
        old = json.load(open(f"$REP4/rows/{setting}.{a}.summary.json"))
        same = all(new[key] == old[key] for key in ("records", "alignments", "rows", "rows_by_state"))
        differ += not same
        print(setting, a, "same rows as run 004" if same else "ROWS DIFFER FROM RUN 004")
        print("   set aside:", new["junctions_set_aside"], "junctions,", new["rows_set_aside"], "rows,",
              "unknown:", new["junctions_set_aside_unknown"])
        print("   rows not set aside:", new["rows_by_state_not_set_aside"])
sys.exit(1 if differ else 0)
EOF
```

Expected: `same rows as run 004` eight times. The rule adds columns and takes no row away, so the numbers of records, alignments, and rows, and the rows by state, must be those of run 004. **The script stops if a line says DIFFER. Report it.** `unknown` must be 0 everywhere, since the junction table holds the exon lengths. The number of junctions set aside must be the same in all eight runs, since it follows from the annotation alone. Run 004 counted 664 junctions with an exon of fewer than 20 bases next to them, so I expect 664.

Report, per setting and assembly: rows by state, rows set aside, and rows not set aside by state.

The summaries of `junction_table_summary.py` count candidates with every row, as in run 004. That script is unchanged. Report its control table for `ref` as in run 004, and say that it counts junctions that are set aside as well.

### D. The control by exon length

```sh
for setting in $SETTINGS; do
    python $S/control_by_exon_length.py rows/$setting.ref.per_junction.tsv \
        summary/$setting.ref.control.tsv rows/$setting.ref.junctions.tsv control/$setting.ref
done
```

**This is the most important table of this run.** Put `control/k11_w3.ref.by_cutoff.tsv` and `control/k11_w3.ref.by_length.tsv` at the top of the report, whole, for the kinds `all`, `internal`, and `terminal`. Then the same two tables for `k13_w5`.

The docstring of the script defines the columns. In short: `by_length` gives, for each range of the shorter exon, the junctions and their outcomes. `by_cutoff` gives, for each of 14 cutoffs from 0 to 50 that were fixed before the run, how many junctions it would set aside and how many would still count, and of each group how many are not right.

**Two counts of a junction without its intron at its own gene, and they differ.** `no_intron_at_gene` is an *outcome*: the junction has rows at its gene and none of them has the intron. `any_no_intron_at_gene` counts every junction that has **any** row without its intron at its gene, also when another row of the same junction is exact. Such a junction is right by its outcome and still makes a false place at the gene. Run 004 counted 13 of them for `k11_w3` (`also_without_intron_at_gene`), and the first version of this step could not see them. The reviewer asked for this count, for the junctions that are set aside and for those that still count, at each cutoff. Report `any_no_intron_at_gene_by_outcome` from the two JSON files, and say whether the number for `exact` is the `also_without_intron_at_gene` of `summary/SETTING.ref.summary.json`. It must be.

From run 004 I expect about 530 of the junctions under 20 bases to be not right, and about 121 of the others. I have no number for the ranges in between, and that is what this step is for. **Do not conclude which cutoff is right.** The grid describes. Report the tables, and say in one paragraph what they show.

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
    python $S4/compare_places.py places/k11_w3.$a.places.tsv places/k13_w5.$a.places.tsv \
        places/k11_w3_vs_k13_w5.$a.not_set_aside --not-set-aside
done
```

The last loop compares the two seed settings twice. The first comparison takes every place, as run 004 did, so that its numbers can be set beside those of run 004. The second one takes the places that are set aside out of **both** tables before it looks for overlaps, and is the one to read for places that count. They are not the same: in the first, a place that counts with one setting is called shared when the other setting has only a place that is set aside at that spot.

The places of run 004 were made by every row without its intron. Now only rows that are not set aside make a place, and rows that are set aside and overlap none make places of their own, which are marked. So the number of places differs from run 004, and that is expected.

Report:

1. Per setting and assembly: places, places that are set aside, and flanks written (the line each `places` command prints).
2. Per setting, one table with a row per comparison, from `alleles/SETTING/A.at_B.summary.json`: places, places set aside, and the number in each state, once for all places (`states`) and once for those that are not set aside (`states_not_set_aside`).
3. Per setting, the reasons for `unresolved` and `unknown`, per comparison.
4. For the places of `a4` that are not set aside: the cross table of the state in `ref` against the state in `iso1`, for each setting. In run 004 this table had 0 places that were `empty` in `ref` outside the five groups of genes. Say what it has now.
5. How often the two new reasons occur: `only_junctions_that_are_set_aside_in_other` and `only_set_aside_junction_rows_at_an_empty_site`, per comparison. And `introns_in_other_and_size_fits_another_transcript`.
6. The eight `places/k11_w3_vs_k13_w5.*.json` files as they are, the four of every place and the four of the places that are not set aside, and say for each assembly how the two differ.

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

**A place is described from the members that make it.** A place that counts can name a junction that is set aside, of another gene, when a row of it overlaps the place. The columns `genes`, `gene_types`, `places_of_gene`, `shared_junction_places`, and `nearest_shared_junction` are made from the junctions that are not set aside and the places that are not set aside, and hold a dot for a place that is set aside. The same from every member of every place is in the columns that end in `_all_members`, and in `strata_all_members` of the JSON file. Count with the first set. The second is there to show what the difference is.

Report, for `k11_w3` and for `k13_w5`:

1. `soft_masked` and `lowercase_share_of_the_assembly` for the four assemblies, in one table. **Where `soft_masked` is `no`, the three lowercase columns hold a dot and the lowercase table says `assembly_not_soft_masked`.** Nothing about repeats can be read from such an assembly here. Say which assemblies those are, and do not mask anything yourself in this run. Where it is `yes`, lowercase is what the submitter or NCBI masked, and need not be the same from one assembly to the next.
2. The five tables of `strata` in `strata/SETTING.a4.strata.json` and in `strata/SETTING.ref.strata.json`, whole, and the three of `strata_all_members` beside them. For the other two assemblies, the table by `set_aside` and by `places_of_gene`.
3. For `a4` in `ref` and in `iso1`: of the places that are not set aside, whose `gene_types` is `protein_coding`, and whose `places_of_gene` is at most 5, how many are in each state. This is the part of the table that a truth set for coding retrocopies would draw on. Take it from `strata/SETTING.a4.strata.tsv`, and give the command you counted with. Then say how many places of `a4` have another `gene_types` than `gene_types_all_members`.
4. The 20 genes with the most places that are not set aside in each assembly, by `genes`, with the number of places, and the same by `gene_ids` for every place, as in run 004.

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
seeds_of() {
    case $1 in
        k11_w3) echo "-k 11 -w 3" ;;
        k13_w5) echo "-k 13 -w 5" ;;
        *) echo "no seeds for $1" >&2; return 1 ;;
    esac
}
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
        samtools view -h $R4/aln/$setting.$2.bam \
            | python $S/local_recheck.py original $prefix.targets.tsv $J \
                rows/$setting.$2.summary.json $prefix
        passes=$setting
        if [ $setting != k11_w3 ]; then passes="$setting k11_w3"; fi
        for pass in $passes; do
            minimap2 -a -x splice $(seeds_of $pass) --eqx -P -t $THREADS $prefix.targets.fa \
                $prefix.transcripts.fa \
                | python $T/assembly_junctions.py $J $prefix.local_$pass
            python $S/local_recheck.py report $prefix.targets.tsv \
                $prefix.local_$pass.junctions.tsv $prefix.local_$pass \
                --original $prefix.original.tsv
        done
    done
done
```

This step asks two things, and the report must keep them apart.

**What the alignment to the whole assembly held at the place** (`original`). The records of the transcripts are read again from the alignments of run 004, the same that the rows of step C were made from. Every record of a transcript of a place, on the contig of that place, is passed to the function of the junction script that writes the rows, with the settings that `rows/SETTING.B.summary.json` records. A record has a line for a junction when it has an aligned base between the flanks or holds the junction there. For each junction it says which requirement the record did not meet first, and where the junction lies in that record, at the two positions that its row would have had.

**Where comes before why.** A record that holds the junction in a margin between a flank and the place, or outside the flanks, could not have given the place a row whatever its flanks were like. Such a record is `alignment_beside_the_place` or `junction_aligned_outside_the_flanks`, and what it failed stays in the table of records. Only a record with the junction where the place would lie, on the strand asked for, is asked which requirement it failed: `flank_identity`, `exon_not_aligned`, `flank_not_aligned`, or `junction_not_covered`. A junction with no record between the flanks is `no_alignment_between_the_flanks`, and one with records on the other strand only is `alignment_on_the_other_strand_only`. This is what says why there is no row. The docstring of the script defines each answer. (In the version before this one a record in the margin that failed the identity of a flank made the place `flank_identity`, and a rejected junction was located without the gap that the junction script moves to it, as the reviewer showed. Both are corrected, and both of the reviewer's records are tests.)

**Whether an alignment to the stretch alone shows the junction** (`report`). The stretch between the flanks, with 2,000 bases on each side, is cut out, and the transcripts of the place are aligned to it. This is another alignment. It says what can be recovered close up, and nothing about why the first one gave no row.

A row of the close-up is counted only where the comparison of step E would count it: both of its positions, carried back from the stretch to the assembly, in the stretch where the place would lie, with the same slack, and on the strand that this junction is asked for. `local_recheck.py` takes that stretch and those strands from the alleles table, where `locus_alleles.py` now writes them (`other_counted_start`, `other_counted_end`, and `other_member_strands`), and asks with the same function. Rows of the place's junctions that lie elsewhere on the stretch are listed with where they lie, and a place that has only such rows is `rows_elsewhere_only`. (In the first version of this step any row on the stretch counted, also one in the pad, 2,000 bases from the place, and one on the other strand, as the reviewer showed.)

**Seeds.** The close-up uses the seeds of the alignment that the table was made from: `-k 11 -w 3` for `k11_w3` and `-k 13 -w 5` for `k13_w5`. For `k13_w5` a second pass with `-k 11 -w 3` follows, under its own name (`local_k11_w3`), and measures what the smaller seeds add. Do not put the two passes in one count.

Report:

1. Every `recheck/*.original.json` as it is, and for `k11_w3.a4.at_ref` the table `recheck/k11_w3.a4.at_ref.original.tsv` whole. In run 004, 28 places of `a4` had this reason in `ref`.
2. For each answer of `original` other than `no_alignment_between_the_flanks`: up to 10 lines of `recheck/k11_w3.a4.at_ref.original.records.tsv`, in the order of the file, with every column.
3. Every `recheck/*.recheck.json` as it is, and the tables `recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.tsv` and `recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.junctions.tsv` whole.
4. For `k13_w5`: the two passes side by side, per comparison.

**Connect the two answers junction by junction.** A place gets the answer of its junction that came furthest as a summary (`places_by_the_furthest_original_and_close_up`). In a place with several junctions, that junction and the one that the close-up shows can be two different ones. So any sentence that connects why there was no row with what the close-up finds, such as "the identity of a flank kept the row out, and the close-up shows the junction", is to be counted from `recheck.junctions.tsv` and `junctions_by_original_and_close_up`, where both answers are of the same place, transcript, and junction.

**`original` must find no row between the flanks.** The reason of these places says that the table of rows holds no row of any junction of the place there: on either strand, in the margins as well, in any state, and for the junctions that are set aside too. One such row would have given the place another reason. So the command looks for one in every record, for every junction of the place, by the two positions of the row and the rule of the comparison (both between the flanks, to within 10 bases). If a record gives a row there, the script writes its tables, names the junction `row_between_the_flanks`, and ends with an error, which ends the job script. Report it in full, with the lines of `original.records.tsv` that say `row_between_the_flanks`. It would mean a defect of a script, or records that are not those the rows were made from. Only a row that was written does this. A record that failed a requirement does not, wherever it lies.

The reviewer found two ways in which the version before this one could miss such a row and end well, and both are tests now. An alignment can skip from before one flank to beyond the other, with no aligned base between them, and still give a row whose two positions are between the flanks. And a row can belong to a junction of the place that is set aside, which this step does not ask about. Whether either occurs in the fly data is not known.

**This is a diagnosis.** A place with `without_intron` here is still `unresolved` in the tables of step E, and nothing is to be changed there. Say "the close-up alignment shows the junction without its intron where the place would lie", and not that the place is occupied.

### I. The introns that A4 lacks

Get a library of transposable-element sequences of *D. melanogaster* as FASTA. In this order of preference: the canonical set of transposon sequences that FlyBase distributes, or else the *Drosophila* part of Dfam's curated library. Record the source, its version or release, the address, the date, the number of sequences, and the SHA-256, in `introns/library.txt`, and set `TE` to its path. I could not reach either from where I wrote this, so I give no address. **If neither can be had, leave `TE` empty, say so, and run the step as it is.** It then makes every table but the ones of the elements.

```sh
introns_of() {
    prefix=$1
    if [ $(grep -c '>' $prefix.introns.fa) -eq 0 ]; then
        echo "$prefix: no intron"
        return 0
    fi
    minimap2 -c --eqx -x asm20 -P --no-end-flt -t $THREADS $prefix.introns.fa \
        $prefix.introns.fa > $prefix.each_other.paf
    python $S/paf_coverage.py $prefix.each_other.paf $prefix.introns.fa \
        $prefix.each_other.tsv --not-itself
    if [ -n "$TE" ]; then
        minimap2 -c --eqx -x asm20 -P --no-end-flt -t $THREADS $TE $prefix.introns.fa \
            > $prefix.elements.paf
        python $S/paf_coverage.py $prefix.elements.paf $prefix.introns.fa $prefix.elements.tsv
    else
        echo "$prefix: no library of elements, so no elements.tsv"
    fi
}
for setting in $SETTINGS; do
    python $S/intron_sequences.py alleles/$setting/a4.at_ref.alleles.tsv $J $R4/fa/ref.fa \
        introns/$setting.a4.at_ref
    introns_of introns/$setting.a4.at_ref
    python $S/place_crosswalk.py $REP4/alleles/a4.at_ref.alleles.tsv \
        alleles/$setting/a4.at_ref.alleles.tsv introns/run004_and_$setting.a4.at_ref
done
python $S/intron_sequences.py $REP4/alleles/a4.at_ref.alleles.tsv $J $R4/fa/ref.fa \
    introns/run004.a4.at_ref --legacy-places $REP4/places/k11_w3.a4.places.tsv \
    --legacy-rows $R4/rows/k11_w3.ref.junctions.tsv
introns_of introns/run004.a4.at_ref
```

**Three lists of places, kept apart.** The places of this run that `ref` holds with introns, once for each seed setting, and the 31 places that run 004 listed (`run004`). The rule for short exons changes which places there are, so the lists differ. The old list is kept as it was, with its members as they were. `place_crosswalk.py` sets it beside each new one: every old place is `retained`, `regrouped`, or `lost`, and every place that is new in the state is `new`. Report the two `crosswalk.json` files as they are and the two `crosswalk.tsv` tables whole.

**What is written is the intron that a row shows, and never the annotation.** A place is `with_introns` because `ref` has rows of its junctions with their introns where the place would lie. The alleles table of step E now lists those rows (`other_rows`), and `intron_sequences.py` takes from each one the stretch between its two positions. It then compares that stretch with the annotation: `annotated` (the annotated intron of that junction, on its strand), `shifted` (it overlaps that intron, and an end differs), or `elsewhere`. `links.tsv` has one line per place, junction, and row with both sets of coordinates. (The first version cut out the annotated intron whenever it lay between the flanks, also for a place that is not at the annotated gene, as the reviewer showed.)

For the tables of run 004, which do not list the rows, the script finds them again in the junction rows of that run, with the stretch, the slack, and the strands that run 004 used, by the same function. It checks what it finds against the two counts of the old table, and ends with an error if a place does not fit. I ran it on the archived tables without the rows, which are on the cluster: the 31 places are read, 29 of them `yes` in `at_annotated_gene`, and none has a clipped flank, so the stretch is known to the base for all of them. **Expected: 31 places, none with a note. Report any note.**

`places.tsv` counts the distinct stretches of a place (`introns`) and its lines in the links table (`links`) apart. Three transcripts that share one intron are one stretch and three links. The FASTA file has each stretch once, named `contig:first-last`, and `introns.tsv` has one line under the same name, with the strands of its rows in a column.

**`--no-end-flt` is needed, and the first version did not have it.** With the preset alone, minimap2 2.31 writes one half of an alignment and not the other when a long gap lies in its middle. I aligned an element of 1,200 bases with 300 unrelated bases put into its middle to the element: one alignment of 602 bases came out, and the other 598 bases were not reported, with `-P` and without it. The same happened to an element with 300, 1,000, or 3,000 of its bases taken out. With `--no-end-flt` every one of these was aligned in full across the gap. The option keeps the seeds at the end of a chain, which the preset takes away before aligning. Elements in a genome are often copies with a stretch missing, so without it the shares below would be too low. **Run the check at the end of this step on the cluster, whatever the version, and put what it printed in the report.**

**Covered means: a base of the other sequence opposite it.** `paf_coverage.py` reads the CIGAR string of each alignment (`minimap2 -c`). A base of the intron counts as covered when an alignment sets a base of the element opposite it. The bases of an insertion have none and do not count, though they lie inside the alignment. `best_target_covered` is the share by that count for the element that covers most, and `best_target_spanned` the share that the alignments of that same element span from their first aligned base to their last. `best_target_identity` is over aligned bases, and `best_target_identity_with_gaps` over alignment columns. `widest_target` is the element whose alignments span the most, which can be another element than the one that covers the most. The same count is used for one intron against another. (The first version counted the span, so that an intron of 1,000 bases aligned to an element of 800 with `400=200I400=` came out as covered in full, as the reviewer showed.)

Report, for each of the three lists:

1. `introns/NAME.introns.json` as it is, `introns/NAME.places.tsv` whole, and every line of `introns/NAME.links.tsv` whose `match` is not `annotated`. Run 004 had two places that were not at the annotated gene, of `CG2637` and `CG1358`. Say what their lines hold.
2. One table with a row per intron that joins three files by the name of the intron: from `introns.tsv` the genes, strands, length, `match`, `ends`, `repeat_before`, `repeat_after`, and `lowercase`. From `each_other.tsv` the share covered by other introns and the best one. From `elements.tsv` the share covered by elements, the best element with its bases and shares (`best_target_covered_bases`, `best_target_covered`, `best_target_spanned`), both identities, the widest element with its share, and the two columns that end in `_by_one_target`.
3. How many introns are covered by one element for 90% or more of their length, how many by one other intron, and how many by neither. **Count the lines with `yes` in `covered_90_by_one_target`, and do not count from the printed shares.** A share is printed with four decimals, and 8,187 of 9,097 bases, which is 89.997%, prints as `0.9000`. The column is decided from the whole numbers: ten times the bases covered against nine times the length. An intron of 9,097 bases is in the list of run 004. Then the same with `spanned_90_by_one_target`, under its own name, so that it can be seen what the difference is. That column asks whether any one element spans 90% of the intron, by the widest element.

**Call them by what was measured:** "90% of its bases lie opposite bases of element X, at an identity of Y". Whether the sequence was inserted in the reference strain, and when, is not shown by this step.

The check of the aligner:

```sh
python - <<EOF
import random
rng = random.Random(7)
element = "".join(rng.choice("ACGT") for _ in range(1200))
extra = "".join(rng.choice("ACGT") for _ in range(300))
open("introns/check.element.fa", "w").write(f">element\n{element}\n")
open("introns/check.query.fa", "w").write(f">with_300_more\n{element[:600]}{extra}{element[600:]}\n")
EOF
minimap2 -c --eqx -x asm20 -P --no-end-flt introns/check.element.fa introns/check.query.fa \
    > introns/check.paf
python $S/paf_coverage.py introns/check.paf introns/check.query.fa introns/check.tsv
cat introns/check.tsv
```

Expected: `best_target_covered` 0.8000 and `best_target_spanned` 1.0000, with `no` in `covered_90_by_one_target` and `yes` in `spanned_90_by_one_target`.

### J. Resources

One table with a row per `assembly_junctions.py` command of step C, from `logs/`: wall time and maximum resident set size. Add the wall time of the flank alignments of step E as a whole, per setting.

## Known limits of this run

- **No truth.** The control of step D is the only part with a known answer, and it covers junctions with their introns at the gene.
- **The control describes one annotation on one assembly with one aligner.** A cutoff that fits the RefSeq annotation of the fly need not fit another annotation or genome. The benchmark of constructed genes in step 0 suggests that the outcome depends on the splice sites as well as on the length.
- **The alignments are those of run 004.** Nothing about the aligner is measured again.
- **A place that is set aside is still compared**, with all of its junctions, and stays in the tables. Counts for a truth set are the counts of places that are not set aside.
- **Lowercase is whatever the submitter or NCBI masked.** It is not a repeat annotation, and the four assemblies need not have been masked the same way. An assembly without a lowercase base says nothing here. An own repeat annotation, with its version, is left for when the project needs to say where a repeat came from or to compare kinds of repeat between assemblies.
- **A gene with many places** is a repeat, a gene family, or a gene with many copies, and this run does not say which.
- **The close-up of step H is another alignment than the tables.** An alignment to a stretch of a few thousand bases has nothing else to choose, so it finds more than one to a whole assembly, right and wrong. Why the first alignment gave no row is answered by its own records, and by nothing else.
- **`original` in step H names the first requirement that was not met**, by the record that came furthest. It does not say that the junction would have had a row had that one requirement been met.
- **Step I aligns with a preset for similar sequences.** An element that has diverged far from the library, or a piece of a few hundred bases, is not found: 250 bases at 85% identity inside other sequence got no alignment when I tried. The shares of step I are then too low, and "covered by neither" does not mean "no element".
- **The 31 places of run 004 are read with the rule of run 004**: every junction counts, and a row is asked for on the strands of the place, not of each junction. That is how that run came to the list, and it is kept so that the list stays the same list.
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
5. From step E: every `places/*.places.tsv`, the `places/k11_w3_vs_k13_w5.*` files of both comparisons, and under `alleles/` every `alleles.tsv` and `summary.json`.
6. From step F: every `strata/*.strata.json` and `strata/*.strata.tsv`.
7. From step G: every `diagnosis/*.flanks.json`, and `diagnosis/k11_w3.a4.flanks.tsv`.
8. From step H, under `recheck/`: every `targets.tsv`, `original.tsv`, `original.records.tsv`, `original.json`, `recheck.tsv`, `recheck.junctions.tsv`, and `recheck.json`. Not the FASTA files, and not the junction rows of the close-up alignments.
9. From step I, under `introns/`: every `introns.tsv`, `links.tsv`, `places.tsv`, `introns.json`, `each_other.tsv`, `elements.tsv`, `crosswalk.tsv`, and `crosswalk.json`, then `library.txt` with the record of the library, and `check.tsv`. Not the FASTA files and not the PAF files (rule 3).
10. `files.sha256` for everything in the directory, and a table of the files left on cluster storage with path, size, and checksum. That table lists, among the others, every FASTA file of steps H and I and the library of elements.

Skip any single file over 5 MB, and report its size, line count, and checksum instead. The pull request must not change any tracked file outside `docs/dev/run-reports/005/`.
