#!/usr/bin/env bash
# Runs the whole curation again from the inputs, in the order of the steps.
# Expects, beside the folder bai-panel-curation/:
#   inputs/   the downloads listed in inputs.tsv (same sub-folders and file names)
#   work/env/ an environment with blast 2.17.0, miniprot 0.18, poppler (pdftotext, pdfinfo), python 3.12, xlrd
#             (mamba create -y -p work/env -c conda-forge -c bioconda blast miniprot poppler python=3.12 xlrd)
# judgments.tsv is read by step 2 (lines "which_gene:<role>"); it is written by hand and is not made here.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="$HERE/../../work/env/bin/python"
"$PY" "$HERE/01_original_entries.py"        # step 1  -> original_entries.tsv
"$PY" "$HERE/02_resolve_names.py"           # step 2  -> resolved_names.tsv
"$PY" "$HERE/02b_check_against_adf2.py"     # step 2  -> adf2_crosscheck.tsv (cross-check, source of 8 judgments)
"$PY" "$HERE/03_gene_structure.py"          # step 3  -> genes.tsv, transcripts.tsv, protein_check.txt
"$PY" "$HERE/04_protein_search.py"          # step 4  -> alignments/step4_blastp.tsv.gz, pairs.tsv, family_members.tsv, step4_entries.tsv
"$PY" "$HERE/05_junctions.py"               # step 5  -> step5_junctions.tsv
"$PY" "$HERE/06_genome.py"                  # step 6  -> alignments/step6_miniprot/, step6_windows.tsv, step6_junctions.tsv, step6_parse_check.txt
"$PY" "$HERE/07_whose_junction.py"          # step 7  -> family_junctions.tsv, step7_junctions.tsv
"$PY" "$HERE/08_surroundings_flanks.py"     # step 8  -> alignments/step8_*, step8_entries.tsv
"$PY" "$HERE/09_outcome.py"                 # step 9  -> entries.tsv, junctions.tsv, summary.txt
"$PY" "$HERE/09b_selfcheck.py"              # check of the scripts -> selfcheck.txt
