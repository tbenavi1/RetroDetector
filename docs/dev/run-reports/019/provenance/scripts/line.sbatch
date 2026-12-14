#!/bin/bash
#SBATCH --job-name=rd019_line
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=4-00:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run019/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.err
# Run specification 019, the scored run on the lines of Tan et al. 2016: the rehearsal (steps C, D to H, and I) and a line (steps D to H).
#
# Written by the HPC agent with make_job_scripts.py. Between the lines "# ---- specification" and
# "# ---- end" stands the text of the specification, byte for byte. The lines around it give the
# names that the specification leaves to the cluster, and change no option of bwa, samtools,
# retrodetector, or any script of the repository.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run019
C=$R/RetroDetector
RUN_COMMIT=467e0c30d86348699a39f6e1f24b6660c0370e37   # typed from the message that starts the run
READS=/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/fastq
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
ISO1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=$SLURM_CPUS_PER_TASK
cd $R/work
# One script for the rehearsal and for each of the nine lines, so that the rehearsal runs the job
# script of a line. LINE is given at submission (sbatch --export=ALL,LINE=...).
LINE=${LINE:?}
case "$LINE" in
    rehearsal) JOB=rehearsal ;;
    303|306|335|380|399|427|437|714|859) JOB=line$LINE ;;
    *) echo "no line of this run: $LINE" >&2; exit 1 ;;
esac
# ---- specification, the first block of every job
set -euo pipefail
unset RETRODETECTOR_REVISION
test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"
test -z "$(git -C $C status --porcelain --untracked-files=no)"
mkdir -p provenance/versions
{ samtools --version; bwa 2>&1 || true; python --version; git --version; } \
    > provenance/versions/$JOB.txt
test "$(sed -n 1p provenance/versions/$JOB.txt)" = "samtools 1.16.1"
test "$(sed -n 2p provenance/versions/$JOB.txt)" = "Using htslib 1.21"
grep -q '^Version: 0.7.17-r1188$' provenance/versions/$JOB.txt
S=$C/docs/dev/run-specs/019
B=$C/docs/dev/benchmarks
T=$C/docs/dev/truth-sets/tan-2016
REP8=$C/docs/dev/run-reports/008
RD="env PYTHONPATH=$C/src python -m retrodetector"
EVENTS_SUM=6a3382061c24720815281f75c805eb6539f18c445fc0b947a91cbae0d29c5a59
LINES_SUM=9cff1abac9506ac1d3115505e8948bbaf78d8e01022229d926494ce3fb13a1b3
J_SUM=cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1
TX_SUM=a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c
GENOME_SUM=4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415
# ---- end
mkdir -p provenance/jobs
echo "job=$JOB slurm=$SLURM_JOB_ID host=$(hostname) threads=$THREADS start=$(date -Is)" > provenance/jobs/$JOB.$SLURM_JOB_ID.txt
PS4='+ [$(date +%T)] '
set -x
if [ "$LINE" = rehearsal ]; then
# ---- specification, step C
sed -n '/SRR10728584_[12]\.fastq\.gz$/p' $C/docs/dev/run-reports/001/provenance/inputs/downloads.sha256 \
    | sed "s#  #  $ISO1/#" > provenance/rehearsal-reads.sha256
test "$(wc -l < provenance/rehearsal-reads.sha256)" -eq 2
sha256sum -c provenance/rehearsal-reads.sha256 > provenance/rehearsal-reads.check.txt
python $S/rehearsal_reads.py --r1 $ISO1/SRR10728584_1.fastq.gz \
    --r2 $ISO1/SRR10728584_2.fastq.gz --pairs 2000000 --out rehearsal
LINE=rehearsal
READS=rehearsal/fastq
REP8=rehearsal/tables
# ---- end
else
    # a line of the nine starts only when the check of the rehearsal has been written
    test -s rehearsal/check.json
fi
# ---- specification, step D
RUNS=$(awk -F'\t' -v line=$LINE '$1 == line {print $2}' $REP8/preflight.lines.tsv | tr ';' ' ')
test -n "$RUNS"
mkdir -p bam
mkdir bam/$LINE
for RUN in $RUNS; do
    RG="@RG\tID:$RUN\tSM:$LINE\tPL:ILLUMINA"
    R1=$READS/${RUN}_1.fastq.gz
    R2=$READS/${RUN}_2.fastq.gz
    mkfifo bam/$LINE/$RUN.fifo
    samtools flagstat -O json bam/$LINE/$RUN.fifo \
        > bam/$LINE/$RUN.transcripts.all.flagstat.json &
    bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t $THREADS -R "$RG" \
        index/transcripts $R1 $R2 | tee bam/$LINE/$RUN.fifo \
        | samtools view -F 4 -b -o bam/$LINE/$RUN.transcripts.bam -
    wait $!
    samtools flagstat -O json bam/$LINE/$RUN.fifo \
        > bam/$LINE/$RUN.genome.all.flagstat.json &
    bwa mem -K 100000000 -t $THREADS -R "$RG" \
        index/genome $R1 $R2 | tee bam/$LINE/$RUN.fifo \
        | samtools view -F 4 -b -o bam/$LINE/$RUN.genome.bam -
    wait $!
    unlink bam/$LINE/$RUN.fifo
done
for TARGET in transcripts genome; do
    PARTS=""
    for RUN in $RUNS; do
        PARTS="$PARTS bam/$LINE/$RUN.$TARGET.bam"
    done
    set -- $PARTS
    samtools view -H $1 | grep -v -e '^@RG' -e '^@PG' > bam/$LINE/$TARGET.header.sam
    for PART in $PARTS; do
        samtools view -H $PART | grep '^@RG' >> bam/$LINE/$TARGET.header.sam
    done
    samtools cat -h bam/$LINE/$TARGET.header.sam -o bam/$LINE/$TARGET.bam $PARTS
    samtools flagstat -O json bam/$LINE/$TARGET.bam > bam/$LINE/$TARGET.flagstat.json
    for RUN in $RUNS; do
        samtools view -@ $THREADS -u -d "RG:$RUN" bam/$LINE/$TARGET.bam \
            | samtools flagstat -O json - > bam/$LINE/$TARGET.$RUN.flagstat.json
    done
done
python $S/reads_in.py --lines $REP8/preflight.lines.tsv --runs $REP8/preflight.runs.tsv \
    --line $LINE --bam bam/$LINE --out bam/$LINE/reads_in.tsv
# ---- end
# ---- specification, step E
samtools view -h bam/$LINE/transcripts.bam | $RD junction-evidence \
    --junctions $J --outdir evidence --prefix $LINE --sample $LINE
# ---- end
# ---- specification, step F
E=evidence/$LINE/$LINE.junction_evidence.tsv
mkdir -p genome
cut -f3 $E | tail -n +2 | sort -u > genome/$LINE.read_names.txt
samtools view -h -N genome/$LINE.read_names.txt -o genome/$LINE.supporting.sam \
    bam/$LINE/genome.bam
$RD genome-evidence --junctions $J --evidence $E --sam genome/$LINE.supporting.sam \
    --outdir genome --prefix $LINE --sample $LINE --probe 10
# ---- end
# ---- specification, step G
mkdir -p junction/$LINE
samtools view bam/$LINE/transcripts.bam | python $B/aligned_at_junction.py records \
    --evidence $E --out junction/$LINE/$LINE.records.tsv
python $B/aligned_at_junction.py compare --records junction/$LINE/$LINE.records.tsv \
    --rows genome/$LINE/$LINE.genome_evidence.tsv \
    --introns genome/$LINE/$LINE.genome_intron_support.tsv \
    --gapless 1 3 5 --out junction/$LINE/$LINE.aligned
# ---- end
# ---- specification, step H
mkdir -p compare/$LINE
samtools view bam/$LINE/transcripts.bam | python $B/between_genes.py distances \
    --evidence $E --out compare/$LINE/$LINE.distances.tsv
python $B/between_genes.py compare --evidence $E \
    --rows genome/$LINE/$LINE.genome_evidence.tsv \
    --introns genome/$LINE/$LINE.genome_intron_support.tsv \
    --distances compare/$LINE/$LINE.distances.tsv \
    --out compare/$LINE/$LINE.between_genes
# ---- end
if [ "$LINE" = rehearsal ]; then
# ---- specification, step I
python $S/rehearsal_check.py --lines $REP8/preflight.lines.tsv --support genome \
    --conditions junction --shared compare --junctions-sha256 $J_SUM \
    --revision $RUN_COMMIT --out rehearsal/check.json
# ---- end
fi
set +x
echo "end=$(date -Is)" >> provenance/jobs/$JOB.$SLURM_JOB_ID.txt
echo "DONE $JOB $(date -Is)"
