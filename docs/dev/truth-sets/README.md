# Truth sets

Scripts for building truth tables without reads. Status: developed and tested on simulated genomes only. Nothing here has been run on a real assembly yet.

The design of the first truth set, with the changes of the review agent's review, is in [`DESIGN.md`](DESIGN.md). It is proposed and waits for Rhyker.

## `assembly_junctions.py`

Reports where an assembly holds each annotated junction, with and without its intron.

```
minimap2 -a -x splice -k 9 -w 3 --eqx -P ASSEMBLY.fa TRANSCRIPTS.fa \
    | python docs/dev/truth-sets/assembly_junctions.py JUNCTIONS.tsv OUT_PREFIX
```

- `TRANSCRIPTS.fa` and `JUNCTIONS.tsv` are the spliced FASTA and the junction table of `retrodetector prepare-annotation`.
- Add `--annotated-assembly` when the assembly is the one the annotation belongs to. The script then says which alignments lie at the gene itself.
- The output columns, the rules, and the meaning of each state are in the docstring of the script.

Three files are written:

- `OUT_PREFIX.junctions.tsv` has one row per junction and place.
- `OUT_PREFIX.per_junction.tsv` has one row for every junction of the junction table, with whether it is informative and the number of places found in each state. A junction with no place without its intron is **not** thereby known to have none. The search can miss a copy, and an assembly can lack it.
- `OUT_PREFIX.summary.json` has the settings and counts.

A retrocopy shows up as an alignment whose junctions are all `no_intron`. The parent gene, and a duplicate that kept its introns, show up as `intron_like`. An intron that is deleted at the parent gene is a single `no_intron` junction in an alignment that is otherwise `intron_like`. A row in the state `other_gap` says that the alignment cannot tell. A junction whose annotated intron is no longer than the allowed gap is `uninformative` in every output, because a small gap cannot show that such an intron is missing.

### Settings

All of these are trial settings, chosen on simulated genomes.

| Setting | Value | Why |
|---|---|---|
| `-P` | on | Keeps every chain. Without it minimap2 drops alignments that score much less than the best one, and a diverged copy scores much less than the parent gene. |
| `-k 9 -w 3` | | The default seeds of the splice preset (`-k 15 -w 5`) miss diverged copies. See the table below. `-k 11 -w 3` finds as many on these seeds. |
| `--flank` | 30 | Transcript bases looked at on each side of the junction. |
| `--min-aligned` | 20 | With 30, most junctions of diverged copies with insertions and deletions are lost. With 10, no more are found than with 20. Each of the two exons at the junction must also be aligned by the same share of its flank bases, so that an alignment that leaves a short exon out does not show its junctions. |
| `--max-gap` | 10 | With 3, a few junctions next to a deletion are lost. 0 is unusable. |
| `--min-flank-identity` | 0.5 | Keeps out an alignment that runs on past the end of a copy. With 0.7, junctions of copies at 80% and 75% are lost. |
| `--max-shift` | 10 | An aligner can place an intron a few bases beside the annotated junction, or split it in two. Without this rule such an intron was reported as missing at the gene itself. |

Junctions of diverged copies found, of those the simulation holds, in the reference and both haplotypes of seeds 11 to 15, by the seeds of the alignment and the share of the changes that are insertions or deletions:

| Seeds | Indel share | 99% | 95% | 90% | 85% | 80% | 75% |
|---|---|---|---|---|---|---|---|
| `-k 15 -w 5` (default) | 0 | 42 of 42 | 42 of 42 | 27 of 30 | 54 of 63 | 27 of 54 | 45 of 54 |
| `-k 11 -w 3` | 0 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 9 -w 3` | 0 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 15 -w 5` (default) | 0.2 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 36 of 54 |
| `-k 11 -w 3` | 0.2 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 9 -w 3` | 0.2 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 15 -w 5` (default) | 0.4 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 51 of 54 | 42 of 54 |
| `-k 11 -w 3` | 0.4 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 9 -w 3` | 0.4 | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |

At every one of these settings all 306 junctions of exact copies and all 1,289 junctions with their intron were found, and no row was wrong or unresolved. A copy is counted once per assembly it is in, so each count is a multiple of three. At an indel share of 0.2, one junction of the copy at 80% is found 4 bases to the side of where the simulation holds it, in each assembly, and is counted here.

### Seeds that were not used to choose the settings

`-k 9 -w 3` with the default thresholds, summed over the three shares of insertions and deletions. "Found" is within 3 bases. Rows and expected junctions are matched one to one.

| Seeds | Role | 99% to 85% | 80% | 75% | Found 4 to 10 bases aside | Exact copies | With intron | Wrong rows | Unresolved rows |
|---|---|---|---|---|---|---|---|---|---|
| 21 to 50 | Run while the script was being changed | 3,789 of 3,789 | 891 of 909 | 813 of 855 | 6 | 4,371 of 4,371 | 21,969 of 21,972 | 0 | 3 |
| 51 to 60 | Held out, run once after the last change | 1,248 of 1,251 | 378 of 378 | 324 of 333 | 3 | 1,512 of 1,512 | 7,764 of 7,764 | 0 | 0 |

The held-out misses at 75% are one copy for which the aligner reported no alignment. What the later seeds and the two reviews showed is described in section 9 of the design, with the results of an earlier version on seeds 41 to 50.

The tables per seed are in `docs/dev/benchmarks/truth_alignment_settings/`, written by the script next to that directory: `junctions.tsv` (seeds 11 to 15, every setting), `later_seeds.tsv`, and `held_out_seeds.tsv`.

### What the simulation does not tell us

- **Repeats and gene families.** The simulated genome is random sequence. On a real genome, `-k 9 -w 3 -P` will produce many more chains, and some will be paralogs. Time, memory, and the number of wrong rows have to be measured on the real assemblies.
- **Real splice sites.** The simulated introns start with GT and end with AG, and nothing else about them resembles a splice site. How often an aligner places a real intron beside the annotated junction is not known.
- **Short exons and tiny introns.** The simulated exons are 80 to 400 bases long and the introns 60 to 1,500. The rules for a short exon and for an intron no longer than the allowed gap are tested on constructed alignments only.
- **Position.** In a diverged copy the aligner can place a junction a few bases to the side, since an insertion or deletion next to it can be written on either side. The comparison counts a junction found 4 to 10 bases aside in a column of its own.

## Still to come

- Joining the tables of two assemblies into locus alleles, matched by their flanks: copy in both, in one only, and intron missing at the parent in one. This is also what tells an empty site from a place that was not found.
- Storing all plausible parents when several transcripts align to one place.
- An independent search of the joined exon ends, as a check on this one.
- The run specification for the real assemblies. It waits for Rhyker's decision on the design.
