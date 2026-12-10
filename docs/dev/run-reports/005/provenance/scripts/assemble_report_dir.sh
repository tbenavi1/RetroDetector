#!/usr/bin/env bash
# Run 005: put the deliverable directory together.
#
#     assemble_report_dir.sh OUT
#
# OUT must not exist. The script deletes nothing: it checks that its inputs are there before it
# writes anything, builds the directory as OUT.partial.PID beside the destination, and renames
# it to OUT as its last step. If a step fails, the partial directory stays for inspection and
# OUT is not created.
#
# It makes the tables and the report again from the files of the run, copies the files that the
# specification lists, refuses FASTA, BAM, SAM, PAF, and junction row tables and any file over
# 5 MB, and writes files.sha256.
set -euo pipefail

R=${RUN_DIR:-/scratch/rranallo-benavidez/retrodetector-work/run005}
W=$R/work
C=$R/RetroDetector
GTF=/scratch/rranallo-benavidez/retrodetector-work/run002/work/inputs/ncbi_fly/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz
JOBS=41647575,41647576,41648399,41650039,41653720,41653727,41653764

if [ $# -ne 1 ] || [ -z "$1" ]; then
    echo "usage: assemble_report_dir.sh OUT   (OUT must not exist)" >&2
    exit 2
fi
OUT=$1
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT exists. Give a destination that does not exist; this script deletes nothing." >&2
    exit 1
fi
if [ ! -d "$(dirname "$OUT")" ]; then
    echo "refused: the parent directory of $OUT does not exist" >&2
    exit 1
fi
TMP=$OUT.partial.$$
if [ -e "$TMP" ]; then
    echo "refused: $TMP exists" >&2
    exit 1
fi

# ---- inputs: every pattern must match at least one file, before anything is written ----
INPUTS=(
    "$R/env/bin/python" "$GTF" "$C/docs/dev/run-reports/004/left-on-cluster.tsv"
    "$R/hpc/scripts/report_tables.py" "$R/hpc/scripts/build_report.py" "$R/hpc/report/005-report.template.md"
    "$R/hpc/run/jobids.txt" "$R/hpc/run/environment/*" "$R/hpc/scripts/*" "$R/hpc/slurm/*"
    "$W/step0/table_comparison.txt" "$W/logs/inputs.check.txt" "$W/logs/*" "$W/logs/left_on_cluster.tsv" "$W/logs/inputs.sha256.tsv"
    "$W/ann/fly/fly.summary.json" "$W/ann/fly/fly.skipped.tsv"
    "$W/rows/*.summary.json" "$W/summary/*.summary.json" "$W/summary/*.ref.control.tsv"
    "$W/control/*.by_cutoff.tsv" "$W/control/*.by_length.tsv" "$W/control/*.json"
    "$W/places/*.places.tsv" "$W/places/k11_w3_vs_k13_w5.*"
    "$W/alleles/k11_w3/*.alleles.tsv" "$W/alleles/k11_w3/*.summary.json" "$W/alleles/k13_w5/*.alleles.tsv" "$W/alleles/k13_w5/*.summary.json"
    "$W/strata/*.strata.json" "$W/strata/*.strata.tsv"
    "$W/diagnosis/*.flanks.json" "$W/diagnosis/k11_w3.a4.flanks.tsv"
    "$W/recheck/*.targets.tsv" "$W/recheck/*.original.tsv" "$W/recheck/*.original.records.tsv" "$W/recheck/*.original.json"
    "$W/recheck/*.recheck.tsv" "$W/recheck/*.recheck.junctions.tsv" "$W/recheck/*.recheck.json" "$W/recheck/*.prepare.txt"
    "$W/introns/*.introns.tsv" "$W/introns/*.links.tsv" "$W/introns/*.places.tsv" "$W/introns/*.introns.json"
    "$W/introns/*.each_other.tsv" "$W/introns/*.elements.tsv" "$W/introns/*.crosswalk.tsv" "$W/introns/*.crosswalk.json"
    "$W/introns/library.txt" "$W/introns/library.records.tsv" "$W/introns/check.tsv"
    "$W/introns/flybase/*.elements.tsv" "$W/introns/flybase/library.txt" "$W/introns/flybase/library.records.tsv"
    "$W/introns/flybase-source/transposon_sequence_set.fa.gz" "$W/introns/bergman-source/transposon_sequence_set.fa"
    "$W/introns/bergman-source/D_mel_transposon_sequence_set.fa" "$W/introns/library.dfam_drosophila.fa"
)
missing=0
for pattern in "${INPUTS[@]}"; do
    if ! compgen -G "$pattern" > /dev/null; then
        echo "missing input: $pattern" >&2
        missing=1
    fi
done
if [ "$missing" -ne 0 ]; then
    echo "nothing was written" >&2
    exit 1
fi
SACCT=$(sacct -X -n -P --format=JobID,JobName,State,Start,End,Elapsed,AllocCPUS,ReqMem,NodeList,ExitCode -j "$JOBS")
MAXRSS=$(sacct -n -P --format=JobID,MaxRSS,TotalCPU -j "$JOBS" | grep batch)
if [ -z "$SACCT" ] || [ -z "$MAXRSS" ]; then
    echo "sacct gave nothing; nothing was written" >&2
    exit 1
fi

# ---- build, in a new directory beside the destination ----
trap 'status=$?; if [ $status -ne 0 ]; then echo "failed with status $status; the partial directory is left at $TMP, and $OUT was not created" >&2; fi' EXIT
mkdir "$TMP"
mkdir "$TMP"/{step0,stepA,rows,summary,control,places,alleles,alleles/k11_w3,alleles/k13_w5,strata,diagnosis,recheck,introns,introns/flybase,provenance}
mkdir "$TMP"/provenance/{scripts,slurm,run-logs,environment,ann,recheck,report,report/tables}

export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
# the tables and the report, made again from the files of the run
$R/env/bin/python $R/hpc/scripts/report_tables.py $W $C $GTF "$TMP"/provenance/report/tables
$R/env/bin/python $R/hpc/scripts/build_report.py $R/hpc/report/005-report.template.md "$TMP"/provenance/report/tables $R "$TMP"/005-report.md
cp $R/hpc/report/005-report.template.md "$TMP"/provenance/report/

# step 0 and step A
cp $W/step0/table_comparison.txt "$TMP"/step0/
cp $W/logs/inputs.check.txt "$TMP"/stepA/
# step C
cp $W/rows/*.summary.json "$TMP"/rows/
cp $W/summary/*.summary.json $W/summary/*.ref.control.tsv "$TMP"/summary/
# step D
cp $W/control/*.by_cutoff.tsv $W/control/*.by_length.tsv $W/control/*.json "$TMP"/control/
# step E
cp $W/places/*.places.tsv $W/places/k11_w3_vs_k13_w5.* "$TMP"/places/
for s in k11_w3 k13_w5; do
    cp $W/alleles/$s/*.alleles.tsv $W/alleles/$s/*.summary.json "$TMP"/alleles/$s/
done
# step F
cp $W/strata/*.strata.json $W/strata/*.strata.tsv "$TMP"/strata/
# step G
cp $W/diagnosis/*.flanks.json $W/diagnosis/k11_w3.a4.flanks.tsv "$TMP"/diagnosis/
# step H: not the FASTA files, and not the junction rows of the close-up alignments
cp $W/recheck/*.targets.tsv $W/recheck/*.original.tsv $W/recheck/*.original.records.tsv $W/recheck/*.original.json \
    $W/recheck/*.recheck.tsv $W/recheck/*.recheck.junctions.tsv $W/recheck/*.recheck.json "$TMP"/recheck/
# step I: not the FASTA files and not the PAF files
cp $W/introns/*.introns.tsv $W/introns/*.links.tsv $W/introns/*.places.tsv $W/introns/*.introns.json \
    $W/introns/*.each_other.tsv $W/introns/*.elements.tsv $W/introns/*.crosswalk.tsv $W/introns/*.crosswalk.json \
    $W/introns/library.txt $W/introns/library.records.tsv $W/introns/check.tsv "$TMP"/introns/
# step I again with the set that FlyBase distributes: the tables and the record of the library
cp $W/introns/flybase/*.elements.tsv $W/introns/flybase/library.txt $W/introns/flybase/library.records.tsv "$TMP"/introns/flybase/

# provenance. The .gitignore of the repository leaves out folders named "logs", so the logs of the run
# go under run-logs here, and logs/inputs.check.txt of step A under stepA.
cp $R/hpc/scripts/* "$TMP"/provenance/scripts/
cp $R/hpc/slurm/* "$TMP"/provenance/slurm/
for f in $W/logs/*; do
    case $(basename $f) in left_on_cluster.tsv | inputs.check.txt) ;; *) cp $f "$TMP"/provenance/run-logs/ ;; esac
done
cp $R/hpc/run/environment/* "$TMP"/provenance/environment/
cp $W/ann/fly/fly.summary.json $W/ann/fly/fly.skipped.tsv "$TMP"/provenance/ann/
cp $W/recheck/*.prepare.txt "$TMP"/provenance/recheck/
cp $R/hpc/run/jobids.txt "$TMP"/provenance/
printf '%s\n' "$SACCT" > "$TMP"/provenance/sacct.tsv
printf '%s\n' "$MAXRSS" > "$TMP"/provenance/sacct.maxrss.tsv
cp $W/logs/left_on_cluster.tsv "$TMP"/left-on-cluster.tsv

# ---- guards ----
bad=$(find "$TMP" -type f \( -name '*.fa' -o -name '*.fasta' -o -name '*.fna' -o -name '*.gz' -o -name '*.embl' \
    -o -name '*.bam' -o -name '*.sam' -o -name '*.paf' -o -name '*.per_junction.tsv' -o -name '*.pyc' \
    -o \( -name '*.junctions.tsv' ! -name '*.recheck.junctions.tsv' \) \) | head)
if [ -n "$bad" ]; then echo "refused: $bad" >&2; exit 1; fi
big=$(find "$TMP" -type f -size +5000k | head)
if [ -n "$big" ]; then echo "over 5 MB: $big" >&2; exit 1; fi
ignored=$(find "$TMP" -type d -name logs | head)
if [ -n "$ignored" ]; then echo "a folder that the repository ignores: $ignored" >&2; exit 1; fi
empty=$(find "$TMP" -type d -empty | head)
if [ -n "$empty" ]; then echo "empty directory: $empty" >&2; exit 1; fi
# a table of junction rows has the column gap_shift; none may be here under another name
rows=$(grep -l -m1 -P '^gene_id\ttranscript_id\tjunction_index\tjunction_position\t.*\tgap_shift\t' -r "$TMP" --include='*.tsv' | head || true)
if [ -n "$rows" ]; then echo "a table of junction rows: $rows" >&2; exit 1; fi

(cd "$TMP" && find . -type f ! -name files.sha256 | sed 's#^\./##' | LC_ALL=C sort | xargs sha256sum > files.sha256)

# ---- the last step: give the directory its name ----
if [ -e "$OUT" ] || [ -L "$OUT" ]; then
    echo "refused: $OUT appeared while this script ran; the result is left at $TMP" >&2
    exit 1
fi
mv -T "$TMP" "$OUT"
echo "files: $(find "$OUT" -type f | wc -l)  size: $(du -sh "$OUT" | cut -f1)  largest: $(find "$OUT" -type f -printf '%s %p\n' | sort -n | tail -1)"
