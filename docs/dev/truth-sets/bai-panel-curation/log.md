# Log of the curation of the Bai et al. 2007 retrogene panel (Release 6)

Curator: Claude (model `claude-fable-5-2`), started by Rhyker in `/scratch/rranallo-benavidez/bai-panel/`.
Times are UTC (local time is UTC-7; local date 9 December 2026). The times of the section headings are approximate: they are reconstructed from the modification times of the files and from the order of the commands, which is exact.

## 0. What I knew beforehand (rule 8), written before any work

Written 2026-12-10T02:50Z, before any download, search, or installation. The only actions before this
statement were: reading `bai-panel-curation-protocol.md`, listing my own (then otherwise empty) folder,
listing my memory folder (empty: no file in it), and asking the shell which programs are on the path.

- **RetroDetector, its repository, its results:** nothing. Nothing about it is in my context, my memory
  (the memory folder for this working folder is empty), or my instructions, other than what the protocol
  file itself says. I have opened no file of the project and no page of its repository.
- **The panel:** nothing other than the protocol file. I have no table, no list of genes, and no result
  for any entry in my context.
- **General knowledge from training:** I know, as general background, that Bai, Casola, Feschotte and
  Betran published a paper on retrogenes in *Drosophila* in Genome Biology in 2007, and I know some
  well-known *Drosophila* retrogenes from the literature in general. This is public background of the
  kind rule 10 allows me to read, not a result of the project. I will not use recollection for any
  decision: every decision is taken from a source that I open and name.
- **My instructions outside the protocol:** Rhyker's message was: read the protocol and proceed; the
  review agent has already reviewed the protocol; I may install tools, perhaps with mamba. My session's
  standing environment notes concern another project of the lab (`barthel-lab/KaryoScope-analysis`,
  SLURM, data folders of that project). They hold nothing about RetroDetector or this panel.
- The protocol's header says "Status: draft, to be checked by the review agent before it is used".
  **read** (Rhyker's message): the review agent has reviewed it. I proceed on that statement.

Conclusion: nothing to stop for under rule 8.

Protocol file: `/scratch/rranallo-benavidez/bai-panel/bai-panel-curation-protocol.md`,
SHA-256 `cb368a6c753da26dcb5f16d27988a43f8f410844c81f47991631c65950595330`.

## 1. Layout of the folder (judgment)

- `/scratch/rranallo-benavidez/bai-panel/inputs/` : downloads (section 3 of the protocol).
- `/scratch/rranallo-benavidez/bai-panel/work/` : intermediate files that can be made again from the inputs (BLAST databases, extracted windows, the program environment).
- `/scratch/rranallo-benavidez/bai-panel/bai-panel-curation/` : the deliverables of section 6.

Reason: section 6 lists `inputs.tsv`, not the inputs themselves, as a deliverable; the genome is large and
is identified by its checksum. Everything stays inside my own folder (rule 1).

## 2. Commands and files

Commands are listed in the order they were run. Paths are relative to `/scratch/rranallo-benavidez/bai-panel/` unless absolute.

### 2026-12-10T02:49Z  programs on the path
`command -v` for blastp, blastn, makeblastdb, miniprot, exonerate, diamond, mamba, conda, python3, pdftotext, pdftoppm, samtools, curl, wget, R.
Result (**ran**): blastp, blastn, makeblastdb, miniprot, exonerate, diamond, pdftotext, pdftoppm, R are missing.
mamba 2.4.0, conda, python3 3.12.13 (`/tgen_labs/barthel/software/miniforge3_new/envs/karyoscope/bin/python3`), samtools, curl, wget are present.
Rhyker allowed installing tools with mamba.

`mkdir -p inputs work bai-panel-curation/scripts bai-panel-curation/alignments`

### 2026-12-10T02:51Z  installation (allowed by Rhyker)
`mamba create -y -p work/env -c conda-forge -c bioconda blast miniprot poppler python=3.12`
Result (**ran**): environment at `work/env/` inside my folder. blastp/blastn/makeblastdb 2.17.0+, miniprot 0.18-r281,
pdftotext/pdftoppm/pdfinfo (poppler) 26.12.0, Python 3.12.16. mamba's package cache is outside my folder (mamba's default); I wrote nothing else outside the folder.
Later: `mamba install -y -p work/env -c conda-forge xlrd` (to read the `.xls` of Additional data file 2).

### 2026-12-10T02:54Z  downloads into `inputs/` (all with `curl -sSL`, browser user agent for Springer and FlyBase)
| File | Address | Size (bytes) | SHA-256 |
|---|---|---|---|
| `inputs/bai2007/13059_2006_1493_MOESM1_ESM.pdf` | `https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fgb-2007-8-1-r11/MediaObjects/13059_2006_1493_MOESM1_ESM.pdf` | 116978 | `6b14788757247f20d2f0fb775a5c9f2819286ab3e9f53dcf904b3def94628134` |
| `inputs/bai2007/13059_2006_1493_MOESM2_ESM.xls` | same folder, `13059_2006_1493_MOESM2_ESM.xls` (I tried `.pdf`, `.xls`, `.doc`; `.pdf` and `.doc` gave 404 and I deleted those two error pages, my own downloads) | 76288 | `96fe52a5a98147257365fb03e41a83d66f4e3f5f90a1d01afb0dac6b937879b0` |
| `inputs/refseq/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz` | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/` + file name | 44235956 | `e69e907b5e87ce756236dcef93e82001cfd08f1a0ed5f22e36cbbd3a87ebc57d` |
| `inputs/refseq/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz` | same folder | 7472346 | `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa` |
| `inputs/refseq/GCF_000001215.4_Release_6_plus_ISO1_MT_protein.faa.gz` | same folder | 9785243 | `4bf959b02c5b4c58accb36552e30bbf77f5088713b155ef4e02f4e6edc2d9dff` |
| `inputs/refseq/md5checksums.txt`, `assembly_report.txt`, `README_annotation.txt` (the last is NCBI's `annotation_hashes.txt`, saved under that name) | same folder | small | not used for any decision |
| `inputs/flybase/fbgn_annotation_ID_fb_2026_03.tsv.gz` | `https://s3ftp.flybase.org/releases/current/precomputed_files/genes/` | 239903 | `368327a0c41eadf3606cdc3f9ac75918f4c99dff7cf33c07d1d50904fb757aaf` |
| `inputs/flybase/fb_synonym_fb_2026_03.tsv.gz` | `https://s3ftp.flybase.org/releases/current/precomputed_files/synonyms/` | 11943023 | `e229f1a3be7124fa04fd70e04db4432e9bddcde38408d8840af2caedd002ecce` |
| `inputs/flybase/gene_map_table_fb_2026_03.tsv.gz` | `.../precomputed_files/genes/` | 535529 | `1fc2f20e1fbf82bbec198f268aeff8bfcea3345f7777e2b9ded43a801ddada5c` (downloaded, looked at the first lines, not used) |

- **ran**: the SHA-256 of the genome and of the GTF are the two that the protocol demands. Both match.
- **ran**: the MD5 of the three RefSeq files agree with NCBI's `md5checksums.txt`.
- **read** (GTF header): `#!annotation-source FlyBase Release 6.54`, assembly `GCF_000001215.4`. **read** (`annotation_hashes.txt`): features last changed 2023/12/27.
- **read** (FlyBase file headers): release FB2026_03, tables generated 31 August 2026.
- FlyBase addresses tried first: `https://ftp.flybase.net/...` (TLS handshake failure), `https://ftp.flybase.org/...` (host not found). `s3ftp.flybase.org` answered; I listed `genes/` and `synonyms/` there.
- Files opened to see their format (first lines only): the GTF, the protein FASTA, the headers of the genome FASTA (1870 sequences), `assembly_report.txt`, the three FlyBase tables.

### Step 1 (about 02:55Z to 02:59Z)
- `pdfinfo`, `pdftotext -layout` (whole file, to `work/adf1_layout.txt`), `pdftoppm -r 110 -png` (to `work/pages/p-1.png` ... `p-4.png`).
- `python scripts/01_original_entries.py` -> `original_entries.tsv`, 97 lines. The script takes the text page by page with `pdftotext -layout`, and compares it with a second extraction (`pdftotext -raw`), token by token.
- What I checked about the extraction (**ran**, and for the pages **read** from the rendered images, which I looked at one by one):
  - Rows per page: 18, 31, 30, 18 = 97, counted by the script and counted by me on each rendered page. The same.
  - Page breaks: page 1 ends with CG2528 and page 2 starts with Sep5; page 2 ends with CG7423 and page 3 starts with Gs1; page 3 ends with Ef1α48D and page 4 starts with Pp1-87B. No row wraps across a break. The header is on page 1 only.
  - No cell runs over two lines. The only two-line cell is the header "Parental / gene". No line of the text that looks like a table row failed to parse (0), and every row has 11 fields.
  - All 97 rows are confirmed by the second extraction (11 tokens each, in order).
  - I read the retrogene and the parental-gene column of every row on the rendered pages against the table: the same, with the Greek letters (Scsα, Prosα3T, Prosα6T, α-Man-I, αTub84D, αTub84B, CkIα twice, Prosβ5R1, Ef1α48D, Ef1α100E, Pp1α-96A, γSnap) as letters α, β, γ. The numeric columns I compared for the first and last row of each page and for scattered rows, not for every cell.
  - The string `Genel(2)01810` (entry 47, parental gene) is what the PDF holds, on the page and in both extractions. It is kept as it is.
  - The P-values of most rows are in bold type in the PDF. Bold is not kept in the table.
- Judgment: the published header has "Chr." and "Intron #" twice. The columns are named `Chr. (retrogene)`, `Intron # (retrogene)`, `Chr. (parental gene)`, `Intron # (parental gene)`. The cells are unchanged.
- **read** (caption of the file): "First 76 genes are typical retroposed genes, there are 11 retroposed genes that recruited new introns and exons from the insertion site (chimeric retrogenes), next 6 genes are partial retroposition events of which 2 of them also recruited new introns and exons, and the last 6 genes are three events of retroposition with subsequent tandem duplication." 76 + 11 + 6 + 6 is 99, not 97. **inferred**: the 11 include the 2 partial ones (rows 77 to 85 are 9 rows, rows 86 to 91 are 6, rows 92 to 97 are 6; 76 + 9 + 6 + 6 = 97). The file holds 97 rows, the number the paper gives, so the stop rule of step 1 does not apply.

### Step 2 (about 02:59Z to 03:03Z)
- `python scripts/02_resolve_names.py` -> `resolved_names.tsv` (two lines per entry).
- First run, without judgments: all 105 published CG identifiers are the current annotation ID of exactly one gene. Of the 89 published symbols, 43 are current symbols, 38 earlier symbols or synonyms, 4 `ambiguous_symbol` (parents of entries 2, 24, 45, 70), 4 `not_found` (parents of entries 17, 37, 47, 82).
- Judgment (how a string is compared): exact comparison, case kept, against FlyBase's current symbols, then its symbol synonyms, then its full names. FlyBase's tables write the Greek letters of current symbols as words (`alphaTub84B`), so a published symbol with a Greek letter is also compared with the letter written out (α alpha, β beta, γ gamma), and a match of that kind with a current symbol is `current_symbol`. I did not compare without regard to case.
- Opened Additional data file 2 (`python -I` with xlrd, printing both sheets). **read**: it gives a CG identifier for the retrogene and for the parental gene of each of the 97 pairs, linked by a pair index.
- `python scripts/02b_check_against_adf2.py` -> `adf2_crosscheck.tsv`. **ran**: all 97 retrogenes are found in the file under the annotation ID I resolved, each with one pair index. Of the 89 parents resolved by rule, 88 have the same annotation ID in the file and 1 (entry 46, α-Man-I) has there an earlier ID (CG32684) of the gene I resolved (CG42275, alpha-Man-Ia).
- Lookups in the FlyBase tables and the GTF for CG1740, CG9091, CG9032, CG10751, CG4254, CG5304, CG12101, CG4443 and the other candidates (CG10174, CG12143, CG9654, CG2830, CG7235) (`zcat | awk`).
- Judgments: the 8 parents that the rules left open are named in `judgments.tsv` (questions `which_gene:parent`). For the 4 ambiguous symbols the published chromosome singles out one gene, as step 2.3 asks, and Additional data file 2 names the same gene. For the 4 symbols that are in no list (`Rpl37a`, `Robl`, `Genel(2)01810`, `Cr1`), the protocol gives no rule; I took the gene that Additional data file 2 of the same paper names for the pair, when its identifier is the current annotation ID of exactly one gene and that gene lies on the published chromosome. `resolved_names.tsv` keeps `status` as the rules found it (`ambiguous_symbol`, `not_found`) and says `resolved_by` = `judgment`, so that these 8 can be set aside by anyone who reads the rule more strictly.
- Second run with `judgments.tsv`: all 194 names resolved; every gene is in the GTF with `gene_id` = `Dmel_` + FlyBase annotation ID and the same FBgn; all are `protein_coding`.
- Judgment (`merged`): the FlyBase tables do not say whether an earlier ID came from a renaming or from a merger. The column `merged` of `resolved_names.tsv` lists, for every resolved gene, the earlier annotation IDs (other than the published name) and earlier FBgn IDs that FlyBase gives for it; `merged:...` therefore means "FlyBase lists earlier IDs for this gene", which includes mergers of long ago. No published CG identifier is an earlier ID of several genes (`split`: 0).

### Step 3 (about 03:03Z)
- `python scripts/03_gene_structure.py` -> `genes.tsv`, `transcripts.tsv`, `protein_check.txt`.
- **ran**: the GTF has 30802 `protein_id` values on CDS lines, the protein FASTA has 30802 sequences, and none is missing on either side.
- **ran**: for 64 proteins of the annotation the coding segments do not add up to three times the protein length (listed in `protein_check.txt`). None of them is a protein of a retrogene or of a stated parent of the panel. Every protein of the panel's genes has frame 0 on its first coding segment.
- Judgment (numbers of introns of a gene): counted as distinct introns over all transcripts of the gene: between coding segments over its protein-coding transcripts, between exons over all its transcripts. The numbers per transcript are in `transcripts.tsv`.

### Options, fixed before step 4 (about 03:04Z; nothing of steps 4 to 9 had been run at this point)
- **blastp 2.17.0+**, default scoring (BLOSUM62, gap open 11, gap extend 1, composition-based statistics 2, no SEG filter, word size as the default task sets it):
  `makeblastdb -in work/proteins.faa -dbtype prot -out work/blastdb/proteins`
  `blastp -task blastp -query work/retrogene_proteins.faa -db work/blastdb/proteins -evalue 10 -max_target_seqs 30802 -num_threads 1 -outfmt "6 qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen nident positive gaps qseq sseq"`
  `-evalue 10` is the default. `-max_target_seqs 30802` is the number of proteins, so that no hit is cut off by a cap. `qseq` and `sseq` are the alignment as the search wrote it; steps 5 and 7 read them.
- **miniprot 0.18-r281**: `miniprot -t 1 -p 0 --outs=0 <window.fa> <protein.faa>` (PAF output with the `cg` and `cs` tags). All other options are defaults (`-j 1`, `-G 200k`, `-N 30`, `--outc=0.1`, scoring).
  Reason for `-p 0 --outs=0`: by default miniprot writes only alignments that score at least 0.99 of the best one, and drops secondary chains below 0.7 of the primary. Step 6 asks what every alignment in the window says (`off_target`, `conflicting_chains`), and says that a window can hold a neighboring gene that resembles the parent too. With the defaults a better-scoring neighbor would hide the alignment at the retrogene. With these two options every chain (up to 30) is written. An extra alignment cannot take an on-target alignment away.
  How I read the output (**read**, miniprot manual page, section "The PAF Format"): `nM` n amino acids and 3n bases; `nI` n amino acids, no bases; `nD` 3n bases, no amino acid; `nF` n bases (frameshift); `nG` n bases and 1 amino acid (frameshift); `nN` intron of n bases in phase 0; `nU`, `nV` intron in phase 1 or 2, n bases and 1 amino acid (the split codon and the intron together, so the intron is n - 3 bases long, after 1 base of the codon for U and after 2 for V). An "intron operation" of step 6 is N, U, or V. An amino acid counts as aligned when it is in an M, U, or V operation.
- **blastn 2.17.0+**: `makeblastdb -in work/genome.fna -dbtype nucl -out work/blastdb/genome`, then
  `blastn -task blastn -dust no -soft_masking false -query work/flanks.fa -db work/blastdb/genome -evalue 10 -max_target_seqs 5000 -num_threads 1 -outfmt "6 qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sstrand"`
  Reason for `-task blastn`: the default task of the `blastn` program is megablast, which is made for nearly identical sequences and misses alignments near 80% identity, which is the line the flank table draws. `-max_target_seqs 5000` is more than the 1870 sequences of the assembly. `-soft_masking false` so that lower-case bases of the genome file are searched like the others.
- **Flank coordinates** (judgment): "starting 150 bases away" is read as: the flank base nearest to the gene is 150 bases from the gene's first (or last) base. With the gene at `start`..`end`: left flank `start-649`..`start-150`, right flank `end+150`..`end+649`, on the forward strand of the contig, clipped at the ends of the contig.

### Step 4 (about 03:05Z to 03:06Z)
- `python scripts/04_protein_search.py` -> `alignments/step4_blastp.tsv.gz` (11,961 alignments), `pairs.tsv`, `family_members.tsv`, `step4_entries.tsv`. The two command lines it ran (`makeblastdb`, `blastp`) are the ones fixed above; they are in `versions.txt`. `work/proteins.faa` is the protein FASTA uncompressed; `work/retrogene_proteins.faa` holds the 140 proteins of the 97 retrogenes.
- **ran**: every query has hits; the most subject proteins hit by one query is 789, far below the cap of 30,802, so nothing was cut off.
- **ran**: 93 published pairs reproduced, 4 not (entries 48, 51, 62, 88). 163 lines in `family_members.tsv` (93 stated parents, 70 other qualifying genes, of which 7 tandem copies). No stated parent fits the description of a tandem copy.
- Judgments (in `judgments.tsv`): best alignment of a pair by bit score; best non-qualifying pair by bit score; distance between genes; what "inside the aligned stretch" means.
- Looked at: counts of `published_pair_reproduced`, the four pairs not reproduced, the tandem copies, the families with more than one entry, the number of qualifying genes per entry.

### Step 5 (about 03:07Z)
- `python scripts/05_junctions.py` (uses `scripts/junc.py`) -> `step5_junctions.tsv`: 241 introns of the parents' proteins, 200 spanned, all 200 with a pair of amino acids. One junction with a fallback (66.6, one amino acid on each side, both anchors face a gap inside the alignment). One junction with an intron of the retrogene inside its interval (36.2).
- **ran**: entries 1, 26, 29, 55 have a reproduced pair and no intron between the coding segments of the parent's protein of the representative pair; entries 24, 57, 58, 77 have introns and none is spanned. Looked up the parents of 1, 26, 29, 55 in `genes.tsv`, `transcripts.tsv`, and `pairs.tsv` to see why (report, item 8).
- Judgments: counting at the ends of a protein; an anchor outside the alignment.

### Step 6 (about 03:08Z to 03:09Z)
- `python scripts/06_genome.py` -> 170 runs of `miniprot -t 1 -p 0 --outs=0` (85 entries, parent window and retrogene window), output in `alignments/step6_miniprot/`, windows and proteins in `work/step6/`; `step6_windows.tsv`, `step6_junctions.tsv`, `step6_parse_check.txt`.
- **ran**: parsing check: 197 alignments, all add up; 63,619 codons of M operations, 52,663 translate to the protein's amino acid (the rest are substitutions); 255 intron operations, 253 GT..AG and 2 GC..AG.
- **ran**: controls 198 `exact`, 0 `shifted`, 2 `missing` (6.2, 53.1). States at the retrogene: 187 `joined`, 1 `intron_there`, 9 `not_aligned`, 2 `off_target`, 1 `unclear_between_anchors`, 0 `conflicting_chains`.
- Looked at, to understand and without changing anything: the junctions that do not show `retrocopy`; the `cg` and `cs` strings of `entry_6.parent.paf` and `entry_53.parent.paf` (the two missing controls: `21D` and `20D` where the annotated introns of 63 and 60 bases are); the retrogene windows of entries 37, 43, 45, 49, 73 (0 alignments each) and 42 (1 alignment, at the parent, which lies inside the window).
- One more command, by hand, to see whether miniprot says anything on its standard error for an empty result: `miniprot -t 1 -p 0 --outs=0 work/step6/entry_37.retrogene.fa work/step6/entry_37.retrogene.faa`. It reports "mapped 1 sequences" and writes no alignment. Nothing was kept from this run.
- Looked at the alignments of entries 93, 94, 95, 96, where a junction has more than one on-target alignment: miniprot writes the same alignment two to four times (entry 95: once with a shorter end). They give one answer.
- Judgments: which amino acids count as aligned; which alignment counts for the control; how the signed distance is measured; an intron operation inside a codon of the pair (did not occur); several on-target alignments with one answer.

### Step 7 (about 03:10Z)
- `python scripts/07_whose_junction.py` -> `family_junctions.tsv` (43 spanned introns of other qualifying genes, in 12 entries), `step7_junctions.tsv`.
- **ran**: of the comparisons, 67 are `far`, 4 `near`, 16 `competitor`, 0 `uncertain_rival`; no `no_common_path`; no gene that could not be examined. `parent_here` over the 185 junctions that show `retrocopy`: 171 `only_candidate`, 4 `clear`, 9 `family`, 1 `uncertain`.

### Step 8 (about 03:11Z to 03:12Z)
- `python scripts/08_surroundings_flanks.py` -> `alignments/step8_blastn_flanks.tsv.gz` (186,161 alignments of any length), `alignments/step8_flank_alignments_100.tsv` (1,872 of 100 bases or more), `step8_entries.tsv`. The command lines (`makeblastdb`, `blastn`) are the ones fixed above. `work/genome.fna` is the genome uncompressed; `work/flanks.fa` holds the 194 flanks.
- **ran**: all 194 flanks are 500 bases, without N, and find their own place over 500 bases at 100%. `not_unique`: right flank of entry 54, right flank of entry 77, left flank of entry 90. 16 retrogenes have an exon of another gene overlapping them.
- Judgments: own place; "covers half"; order of the states; overlapping genes.

### Step 9 (about 03:13Z)
- `python scripts/09_outcome.py` -> `entries.tsv`, `junctions.tsv`, `summary.txt`. The script also makes the first check of step 10 (97 lines, same order as `original_entries.tsv`, all four columns filled) and stops if it fails. It passed.
- `python scripts/09b_selfcheck.py` -> `selfcheck.txt`: a check of my scripts against the genome sequence, 200 of 200 junctions pass all four tests. It translates annotated coding bases; it aligns nothing.
- Looked at `entries.tsv` as a whole, and at the pairs of entries 26, 29, 55.

### Second run from the inputs (about 03:14Z to 03:17Z)
- Wrote `scripts/run_all.sh`. Took the SHA-256 of every file of the folder other than `log.md`, `judgments.tsv` and the scripts (`work/before_rerun.sha256`), ran `bash scripts/run_all.sh` (3 minutes), took them again (`work/after_rerun.sha256`), `diff`.
- **ran**: all files identical, with one expected exception, `adf2_crosscheck.tsv`: its first version was written before the 8 judgments, when those parents were unresolved. I then added the column `parent_resolved_by` to `scripts/02b_check_against_adf2.py` and ran that script again, so that the table says for which parents the agreement is by construction.
- Removed `scripts/__pycache__/` (made by Python, not a deliverable).

### Records (about 03:18Z to 03:23Z)
- `versions.txt`, `inputs.tsv` (the SHA-256 in it were compared with the files: the same), the general judgments in `judgments.tsv` (36 lines with the header).
- A slip: while checking `inputs.tsv` I wrote a temporary list of checksums to my session's scratch folder under `/tmp` (outside my folder). I deleted it at once. It held eight SHA-256 values of my own inputs and nothing else.
- A correction: the times I had first written in the headings of steps 1 to 3 and of the options were guesses and too late. I replaced them with times reconstructed from file times. The order of events is as written: the options were fixed and logged before step 4 was run.
- Checked statements of `judgments.tsv` and `report.md` against the tables (alignments of entries 95 and 96; the alignment of entry 66 around amino acids 473 and 474; flank self-hits; transcripts of the parents of entries 1, 26, 29, 55; junction names of entries 6, 36, 68, 86; the symbol of CG9819). Corrected in the report: the arm of CG9150 (2L), the name of junction 68.3.
- `report.md` written.

### Whether the rules were kept
As in the report, section 1. Rule 5 in particular: after the options were fixed, no option and no threshold was changed, and no table was edited by hand. `judgments.tsv` is the only table written by hand.

### Step 10. Freeze
1. `entries.tsv` has 97 lines, in the order of `original_entries.tsv`, each with `junction_evidence`, `parent`, `placement`, `outcome` (asserted by `scripts/09_outcome.py`, and counted again below).
2. Report and log finished with this section. What follows is done after this line is written and is described here beforehand, because nothing may be written into the folder afterward but the checksums:
3. `find . -type f ! -name SHA256SUMS | LC_ALL=C sort | xargs sha256sum > SHA256SUMS`
4. `sha256sum -c SHA256SUMS`, and a count that the number of lines of `SHA256SUMS` equals the number of files in the folder other than `SHA256SUMS`.
5. `sha256sum SHA256SUMS`, given to Rhyker in my message. It cannot be written into this log, since the log is one of the files that `SHA256SUMS` covers.
