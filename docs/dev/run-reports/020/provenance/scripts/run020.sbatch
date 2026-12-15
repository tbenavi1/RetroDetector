#!/bin/bash
#SBATCH --job-name=rd020
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run020/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run020/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run020/hpc/slurm/%x-%j.err
# Run specification 020, the mapped reads of line 335 at the junction of T09: steps A to E, in one job, once.
#
# Written by the HPC agent with make_job_script.py. Between the lines "# ---- specification" and
# "# ---- end" stands the text of the specification, byte for byte. The lines around it give the
# names that the specification leaves to the cluster, and change no option of samtools or of the
# script of the repository. The tools are the two environments that run 019 used, as they are.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run020
C=$R/RetroDetector
RUN_COMMIT=58da2bb9fc9361034bc12d4e85f3a9e4039329e5   # typed from the message that starts the run
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
R19=/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019
TOOLS=/scratch/rranallo-benavidez/retrodetector-work/run019
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$TOOLS/env/bin:$TOOLS/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
cd $R/work
echo "slurm=$SLURM_JOB_ID host=$(hostname) cores=$SLURM_CPUS_PER_TASK start=$(date -Is)"
# ---- specification, the start block
set -euo pipefail
unset RETRODETECTOR_REVISION
test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"
test -z "$(git -C $C status --porcelain --untracked-files=no)"
mkdir provenance locus records out
{ samtools --version; python --version; git --version; } > provenance/versions.txt
test "$(sed -n 1p provenance/versions.txt)" = "samtools 1.16.1"
T9="python $C/docs/dev/run-specs/020/reads_at_the_junction.py"
# ---- end
which samtools python git
PS4='+ [$(date +%T)] '
set -x
# ---- specification, step A
cat > provenance/inputs.sha256 <<EOF
cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1  $J
a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c  $TX
4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415  $GENOME
5ca35a3959b24e620d686972329ec8f47daa49711376e43d6c840de0dec358fe  $R19/bam/335/transcripts.bam
608458787d33e9cf1d73a0ea43e389d77b463a042b8a3b3dd2311b118caada43  $R19/bam/335/genome.bam
e3ab635cb90f2c7ef9b4a63eaac127e1031a77ee2aa7170a452cbb730c270767  $R19/junction/335/335.aligned.introns.tsv
EOF
sha256sum -c provenance/inputs.sha256
# ---- end
# ---- specification, step B
$T9 locus --junctions $J --transcripts $TX --genome $GENOME --out locus/t09.locus.json
# ---- end
# ---- specification, step C
samtools view -e 'rname=="NM_142141.3" || rname=="NM_169605.3" || rname=="NM_206490.3"' \
    $R19/bam/335/transcripts.bam \
    | $T9 records --space transcripts --locus locus/t09.locus.json \
        --out records/transcripts.records.tsv
samtools view -e 'rname=="NT_033777.3" && pos>=14878957 && pos<=14883131' \
    $R19/bam/335/genome.bam \
    | $T9 records --space genome --locus locus/t09.locus.json \
        --out records/genome.records.tsv
# ---- end
# ---- specification, step D
$T9 tables --locus locus/t09.locus.json \
    --records records/transcripts.records.tsv records/genome.records.tsv --outdir out
# ---- end
# ---- specification, step E
$T9 rows-of-the-gene --table $R19/junction/335/335.aligned.introns.tsv \
    --sha256 e3ab635cb90f2c7ef9b4a63eaac127e1031a77ee2aa7170a452cbb730c270767 \
    --out out/t09.run019_introns.tsv
# ---- end
set +x
echo "lines of git status of the checkout, with ignored files: $(git -C $C status --porcelain --ignored | wc -l)"
echo "DONE $(date -Is)"
