# Truth sets

Scripts for building truth tables without reads. Status: developed and tested on simulated genomes only. Nothing here has been run on a real assembly yet.

## `assembly_junctions.py`

Reports where an assembly holds each annotated junction, with and without its intron.

```
minimap2 -a -x splice -k 11 -w 3 --eqx -P ASSEMBLY.fa TRANSCRIPTS.fa \
    | python docs/dev/truth-sets/assembly_junctions.py JUNCTIONS.tsv OUT_PREFIX
```

- `TRANSCRIPTS.fa` and `JUNCTIONS.tsv` are the spliced FASTA and the junction table of `retrodetector prepare-annotation`.
- Add `--annotated-assembly` when the assembly is the one the annotation belongs to. The script then says which alignments lie at the gene itself.
- The output columns and the meaning of each state are in the docstring of the script.

A retrocopy shows up as an alignment whose junctions are all `no_intron`. The parent gene, and a duplicate that kept its introns, show up as `intron_like`. An intron that is deleted at the parent gene is a single `no_intron` junction in an alignment that is otherwise `intron_like`.

### Why `-k 11 -w 3` and `-P`

- `-P` keeps every chain. Without it minimap2 drops alignments that score much less than the best one, and a diverged copy scores much less than the parent gene.
- The default seeds of the splice preset (`-k 15 -w 5`) miss diverged copies. In simulation, with copies that differ from their parent by substitutions:

| Seeds | 99% | 95% | 90% | 85% | 80% | 75% |
|---|---|---|---|---|---|---|
| `-k 15 -w 5` (default) | 42 of 42 | 42 of 42 | 27 of 30 | 54 of 63 | 27 of 54 | 45 of 54 |
| `-k 13 -w 5` | 42 of 42 | 42 of 42 | 27 of 30 | 54 of 63 | 36 of 54 | 45 of 54 |
| `-k 11 -w 5` | 42 of 42 | 42 of 42 | 30 of 30 | 54 of 63 | 54 of 54 | 45 of 54 |
| `-k 11 -w 3` | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |
| `-k 9 -w 3` | 42 of 42 | 42 of 42 | 30 of 30 | 63 of 63 | 54 of 54 | 54 of 54 |

Junctions of diverged copies found, of those the simulation holds, in the reference and both haplotypes of seeds 11 to 15. At every setting all 306 junctions of exact copies and all 1,289 junctions with their intron were found, and no row was reported that the simulation does not hold. A copy is counted once per assembly it is in, so each count is a multiple of three. The table per seed is `docs/dev/benchmarks/truth_alignment_settings/junctions.tsv`, written by the script next to that directory.

### What the simulation does not tell us

- **Repeats and gene families.** The simulated genome is random sequence. On a real genome, `-k 11 -w 3 -P` will produce many more chains, and some will be paralogs. Time, memory, and the number of unexpected rows have to be measured on the real assemblies.
- **Insertions and deletions.** The diverged copies differ by substitutions only.
- **Position.** In a diverged copy the aligner can place a junction a base or two to the side. The comparison with the simulation allows 3 bases.
- **Thresholds.** `--flank 30 --min-aligned 20 --max-gap 10` are first choices. They are not tuned.

## Still to come

- Joining the tables of two assemblies into classes: copy in both, in one only, and intron missing at the parent in one.
- A best-parent assignment when several transcripts align to one place.
- The run specification for the real assemblies. It waits for the design review.
