#!/bin/bash
#SBATCH --job-name=rd019_setup
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run019/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.err
# Run specification 019, the scored run on the lines of Tan et al. 2016: steps A and B.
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
JOB=setup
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
# ---- specification, step A
mkdir -p index
echo $RUN_COMMIT > provenance/revision.txt
python $T/freeze_files.py --signed 2> provenance/freeze-files.check.txt
printf '%s  %s\n' $EVENTS_SUM $T/assay_events.tsv $LINES_SUM $REP8/preflight.lines.tsv \
    $J_SUM $J $TX_SUM $TX $GENOME_SUM $GENOME > provenance/inputs.sha256
sha256sum -c provenance/inputs.sha256 > provenance/inputs.check.txt
tail -n +2 $REP8/left-on-cluster.tsv \
    | awk -F'\t' -v reads=$READS '{n = split($1, part, "/"); print $4 "  " reads "/" part[n]}' \
    > provenance/reads.sha256
test "$(wc -l < provenance/reads.sha256)" -eq 24
sha256sum -c provenance/reads.sha256 > provenance/reads.check.txt
# ---- end
# ---- specification, step B
bwa index -p index/transcripts $TX
bwa index -p index/genome $GENOME
# ---- end
set +x
echo "end=$(date -Is)" >> provenance/jobs/$JOB.$SLURM_JOB_ID.txt
echo "DONE $JOB $(date -Is)"
