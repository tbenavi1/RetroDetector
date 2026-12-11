#!/bin/bash
#SBATCH --job-name=rd010_main
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=36:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run010/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%j.err
# Run specification 010: the checksum checks of the inputs, then steps A to G in the order of the
# specification, in one script (step H is paralog.sbatch). The commands of each step are those of
# the specification. A command that fails ends the script (set -e), and no later step runs.
# Added by the HPC agent, and nothing else:
#   - /usr/bin/time -v around every bwa, samtools, retrodetector, and python command, as the
#     specification asks
#   - the lines that say which step starts, and logs/ for the records of time and of the checks
#   - the standard error of the two bwa mem commands is kept in logs/ (bwa prints its progress there)
#   - step G runs only if XA_places_added of tags/new.summary.json is not 0, as the specification says
#   - step "left": path, size, line count, and SHA-256 of each file that stays on the cluster
#   - STEPS, which names the steps to run (all of them by default), so that a step that has finished
#     need not run again if a later one has to be submitted again
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run010/hpc/scripts/common.sh
S=$C/docs/dev/run-specs/010
B=$C/docs/dev/benchmarks
mkdir -p index bam tags evidence genome compare benchmark
mkdir -p logs
STEPS=${STEPS:-"checks A B C D E F G left"}
echo "threads $THREADS" > logs/main.threads.${SLURM_JOB_ID:-none}.txt
echo "STEPS=[$STEPS]"
which bwa samtools retrodetector python; samtools --version | head -2; retrodetector --version; python --version
bwa 2>&1 | grep -i '^Version' || true
E=evidence/iso1/iso1.junction_evidence.tsv

step_checks() {
# R1 and R2 against downloads.sha256 of run report 001
(cd $RUN1/Downloads && grep -E '  SRR10728584_[12]\.fastq\.gz$' $REP1/provenance/inputs/downloads.sha256 | sha256sum -c -) | tee logs/check.reads.txt
# TX and J against left-on-cluster.tsv of run report 005, and against the digests that the specification gives
for path in $TX $J; do
    awk -F '\t' -v path="$path" '$1 == path {print $4 "  " path}' $REP5/left-on-cluster.tsv
done > logs/run005.expected.sha256
sha256sum -c logs/run005.expected.sha256 | tee logs/check.run005_work.txt
printf '%s  %s\n' a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c $TX \
    cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1 $J > logs/specification.expected.sha256
cmp logs/run005.expected.sha256 logs/specification.expected.sha256
echo "the digests of TX and J in left-on-cluster.tsv of run report 005 are those of the specification" | tee logs/check.specification.txt
# GENOME against left-on-cluster.tsv of run report 004
awk -F '\t' -v path="$GENOME" '$1 == path {print $4 "  " path}' $REP4/left-on-cluster.tsv > logs/run004.expected.sha256
sha256sum -c logs/run004.expected.sha256 | tee logs/check.run004_work.txt
# OLD_TX_BAM against merged_bams.sha256 of run report 001
(cd $RUN1 && grep -E '  results/BAMS/ncbi_dmel/ISO1/transcriptome/short/[^ ]*\.sorted\.bam$' $REP1/provenance/counts/merged_bams.sha256 \
    | sha256sum -c -) | tee logs/check.old_tx_bam.txt
# LEGACY, the three lists, against result-files.sha256 of run report 001
(cd $REP1 && grep -E '  result-files/Summary/ncbi_dmel/ISO1/short/[^ ]*numspannedjunctions\.tsv$' result-files.sha256 | sha256sum -c -) | tee logs/check.legacy.txt
all="logs/check.reads.txt logs/check.run005_work.txt logs/check.run004_work.txt logs/check.old_tx_bam.txt logs/check.legacy.txt"
if [ "$(cat $all | grep -c ': OK$')" -ne 9 ] || [ "$(cat $all | wc -l)" -ne 9 ]; then
    echo "not all nine files were checked" >&2
    exit 1
fi
ls -l $R1 $R2 $TX $J $GENOME $OLD_TX_BAM > logs/inputs.ls.txt
}

step_A() {
/usr/bin/time -v -o logs/A.bwa_index.transcripts.time bwa index -p index/transcripts $TX
/usr/bin/time -v -o logs/A.bwa_index.genome.time bwa index -p index/genome $GENOME
}

step_B() {
RG='@RG\tID:SRR10728584\tSM:ISO1\tPL:ILLUMINA'
/usr/bin/time -v -o logs/B.bwa_mem.transcripts.time \
bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t $THREADS -R "$RG" \
    index/transcripts $R1 $R2 2> logs/B.bwa_mem.transcripts.stderr.txt \
    | /usr/bin/time -v -o logs/B.samtools_view.transcripts.time samtools view -F 4 -b -o bam/transcripts.bam -
/usr/bin/time -v -o logs/B.bwa_mem.genome.time \
bwa mem -K 100000000 -t $THREADS -R "$RG" \
    index/genome $R1 $R2 2> logs/B.bwa_mem.genome.stderr.txt \
    | /usr/bin/time -v -o logs/B.samtools_view.genome.time samtools view -F 4 -b -o bam/genome.bam -
/usr/bin/time -v -o logs/B.flagstat.transcripts.time samtools flagstat bam/transcripts.bam > bam/transcripts.flagstat.txt
/usr/bin/time -v -o logs/B.flagstat.genome.time samtools flagstat bam/genome.bam > bam/genome.flagstat.txt
cat bam/transcripts.flagstat.txt bam/genome.flagstat.txt
}

step_C() {
old_xa=$(/usr/bin/time -v -o logs/C.count.old_xa.time samtools view -c -d XA $OLD_TX_BAM)
old_sa=$(/usr/bin/time -v -o logs/C.count.old_sa.time samtools view -c -d SA $OLD_TX_BAM)
new_xa=$(/usr/bin/time -v -o logs/C.count.new_xa.time samtools view -c -d XA bam/transcripts.bam)
new_sa=$(/usr/bin/time -v -o logs/C.count.new_sa.time samtools view -c -d SA bam/transcripts.bam)
printf 'old_xa\t%s\nold_sa\t%s\nnew_xa\t%s\nnew_sa\t%s\n' $old_xa $old_sa $new_xa $new_sa | tee logs/C.direct_counts.tsv
/usr/bin/time -v -o logs/C.collate.archive.time samtools collate -O -u $OLD_TX_BAM tags/archive.collate \
    | /usr/bin/time -v -o logs/C.samtools_view.archive.time samtools view -h - \
    | /usr/bin/time -v -o logs/C.tag_places.archive.time python $B/tag_places.py --made tags/archive.made.tsv \
        --summary tags/archive.summary.json > /dev/null
/usr/bin/time -v -o logs/C.samtools_view.new.time samtools view -h bam/transcripts.bam \
    | /usr/bin/time -v -o logs/C.tag_places.new.time python $B/tag_places.py --made tags/new.made.tsv \
        --summary tags/new.summary.json > /dev/null
/usr/bin/time -v -o logs/C.tag_audit.time \
python $S/tag_audit.py --alignment archive tags/archive.summary.json $old_xa $old_sa \
    --alignment new tags/new.summary.json $new_xa $new_sa --out tags/audit.tsv
cat tags/audit.tsv
python -c "import json; print(json.load(open('tags/new.summary.json'))['XA_places_added'])" > logs/C.new_XA_places_added.txt
cat logs/C.new_XA_places_added.txt
}

step_D() {
/usr/bin/time -v -o logs/D.samtools_view.time samtools view -h bam/transcripts.bam \
    | /usr/bin/time -v -o logs/D.junction_evidence.time retrodetector junction-evidence \
    --junctions $J --outdir evidence --prefix iso1
}

step_E() {
cut -f3 $E | tail -n +2 | sort -u > genome/read_names.txt
/usr/bin/time -v -o logs/E.samtools_view.time samtools view -N genome/read_names.txt -o genome/supporting.sam bam/genome.bam
/usr/bin/time -v -o logs/E.genome_evidence.time \
retrodetector genome-evidence --junctions $J --evidence $E \
    --sam genome/supporting.sam --outdir genome --prefix iso1 --probe 10
}

step_F() {
/usr/bin/time -v -o logs/F.samtools_view.time samtools view bam/transcripts.bam \
    | /usr/bin/time -v -o logs/F.distances.time python $B/between_genes.py distances \
    --evidence $E --out compare/distances.tsv
L=$LEGACY/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads
/usr/bin/time -v -o logs/F.compare.time \
python $B/between_genes.py compare --evidence $E \
    --rows genome/iso1/iso1.genome_evidence.tsv \
    --introns genome/iso1/iso1.genome_intron_support.tsv \
    --distances compare/distances.tsv \
    --legacy all=$L.numspannedjunctions.tsv \
    --legacy no_alternate=$L.no_alternate.numspannedjunctions.tsv \
    --legacy no_non_overlapping=$L.no_non_overlapping.numspannedjunctions.tsv \
    --out compare/between_genes
}

step_G() {
if [ "$(cat logs/C.new_XA_places_added.txt)" = "0" ]; then
    echo "step G is skipped: XA_places_added of tags/new.summary.json is 0" | tee logs/G.skipped.txt
    return 0
fi
head -21 tags/new.made.tsv > logs/G.first_lines_of_new.made.tsv
/usr/bin/time -v -o logs/G.samtools_view.again.time samtools view -h bam/transcripts.bam \
    | /usr/bin/time -v -o logs/G.tag_places.again.time python $B/tag_places.py --made tags/new.made.again.tsv \
        --summary tags/new.summary.again.json \
    | /usr/bin/time -v -o logs/G.junction_evidence.time retrodetector junction-evidence --junctions $J --outdir evidence --prefix iso1.tags
cmp tags/new.made.tsv tags/new.made.again.tsv
cmp tags/new.summary.json tags/new.summary.again.json
ET=evidence/iso1.tags/iso1.tags.junction_evidence.tsv
cut -f3 $ET | tail -n +2 | sort -u > genome/read_names.tags.txt
/usr/bin/time -v -o logs/G.samtools_view.genome.time samtools view -N genome/read_names.tags.txt -o genome/supporting.tags.sam bam/genome.bam
/usr/bin/time -v -o logs/G.genome_evidence.time \
retrodetector genome-evidence --junctions $J --evidence $ET \
    --sam genome/supporting.tags.sam --outdir genome --prefix iso1.tags --probe 10
/usr/bin/time -v -o logs/G.with_tags.time \
python $S/with_tags.py --records genome/iso1/iso1.genome_intron_support.tsv \
    --with-tags genome/iso1.tags/iso1.tags.genome_intron_support.tsv --out compare/with_tags
/usr/bin/time -v -o logs/G.samtools_view.third.time samtools view bam/transcripts.bam \
    | /usr/bin/time -v -o logs/G.tag_places.third.time python $B/tag_places.py --made tags/new.made.third.tsv \
        --summary tags/new.summary.third.json \
    | /usr/bin/time -v -o logs/G.distances.time python $B/between_genes.py distances --evidence $ET --out compare/distances.tags.tsv
/usr/bin/time -v -o logs/G.compare.time \
python $B/between_genes.py compare --evidence $ET \
    --rows genome/iso1.tags/iso1.tags.genome_evidence.tsv \
    --introns genome/iso1.tags/iso1.tags.genome_intron_support.tsv \
    --distances compare/distances.tags.tsv --out compare/between_genes.tags
}

step_left() {
set +x
{
printf 'path\tbytes\tlines\tsha256\n'
for f in bam/transcripts.bam bam/genome.bam tags/archive.made.tsv tags/new.made.tsv \
    evidence/iso1/iso1.junction_evidence.tsv evidence/iso1/iso1.junction_support.tsv \
    genome/read_names.txt genome/supporting.sam genome/iso1/iso1.genome_evidence.tsv compare/distances.tsv \
    tags/new.made.again.tsv tags/new.made.third.tsv evidence/iso1.tags/iso1.tags.junction_evidence.tsv \
    evidence/iso1.tags/iso1.tags.junction_support.tsv genome/read_names.tags.txt genome/supporting.tags.sam \
    genome/iso1.tags/iso1.tags.genome_evidence.tsv genome/iso1.tags/iso1.tags.genome_support.tsv \
    genome/iso1.tags/iso1.tags.genome_intron_support.tsv compare/distances.tags.tsv; do
    if [ ! -e $f ]; then continue; fi
    case $f in *.bam) lines=. ;; *) lines=$(wc -l < $f) ;; esac
    printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$lines" "$(sha256sum $f | cut -d ' ' -f 1)"
done
} > logs/left_on_cluster.tsv
cat logs/left_on_cluster.tsv
find . -type f -printf '%s\t%p\n' | sort -k2 > logs/files_of_the_run_directory.tsv
du -sb index bam tags evidence genome compare | tee logs/bytes_on_scratch.txt
set -x
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/main.seconds.${SLURM_JOB_ID:-none}.txt; set -x
done
(cd $C && git status --porcelain) > logs/main.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo "MAIN_DONE steps: $STEPS"
