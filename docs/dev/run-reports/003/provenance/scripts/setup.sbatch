#!/bin/bash
#SBATCH --job-name=rd003_setup
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run003/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run003/hpc/slurm/%x-%j.err
set -euo pipefail
mkdir -p replay compare reach introns presets
# Run specification 003: environments, versions, and the checksum check of the inputs.
R=/scratch/rranallo-benavidez/retrodetector-work/run003
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
export CONDA_PKGS_DIRS=/scratch/rranallo-benavidez/retrodetector-work/conda-pkgs
export PYTHONNOUSERSITE=1
if [ ! -x "$R/env/bin/retrodetector" ]; then
  env -u CONDA_PREFIX -u CONDA_DEFAULT_ENV $CONDA_ROOT/bin/mamba create -y -q -p "$R/env" --override-channels -c conda-forge python=3.12 pip
  ( cd "$R/RetroDetector" && "$R/env/bin/python" -m pip install -e . )
fi
if [ ! -x "$R/tools/bin/minimap2" ]; then
  env -u CONDA_PREFIX -u CONDA_DEFAULT_ENV $CONDA_ROOT/bin/mamba create -y -q -p "$R/tools" --override-channels -c bioconda -c conda-forge minimap2=2.24 samtools=1.16.1
fi
source $R/hpc/scripts/common.sh
V=$R/hpc/run/setup; mkdir -p $V
{ echo "commit: $(git -C $R/RetroDetector rev-parse HEAD)"
  echo "tracked changes: [$(git -C $R/RetroDetector status --porcelain --untracked-files=no)]"
  echo "python: $(python --version) at $(command -v python)"
  echo "retrodetector: $(retrodetector --version) at $(command -v retrodetector)"
  echo "samtools: $(samtools --version | head -1) at $(command -v samtools)"
  echo "htslib: $(samtools --version | sed -n 2p)"
  echo "minimap2: $(minimap2 --version) at $(command -v minimap2)"
  echo "time: $(/usr/bin/time --version 2>&1 | head -1)"
  echo "bash: $BASH_VERSION"
  echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"; echo "kernel: $(uname -srm)"
  echo "mamba: $($CONDA_ROOT/bin/mamba --version | head -1)"; } | tee $V/versions.txt
$CONDA_ROOT/bin/mamba list -p $R/env > $V/env.list.txt
$CONDA_ROOT/bin/mamba list -p $R/tools > $V/tools.list.txt
python -m pip freeze > $V/pip-freeze.txt
# state of the run 001 tree before this run reads it (size, modification time, path)
find $R1/results $R1/Downloads $R1/logs -type f -printf '%s\t%T@\t%p\n' | sort -t$'\t' -k3,3 > $V/run001-tree.before.tsv
wc -l $V/run001-tree.before.tsv
# checksums of every input
printf '%s\n' "$TX_BAM" "$GENOME_BAM" "$GENOME_BAM.bai" "$READS" "$TX_FASTA" "$LEGACY_JUNCTIONS" "$LEGACY_INTRONS" \
    "$LEGACY_SPANNED" "$SAME" "$DIFF" "$FINAL" "$GENCODE_JUNCTIONS" > $V/inputs.list
xargs -P 8 -I{} sha256sum {} < $V/inputs.list | sort -k2 > $V/inputs.sha256
cat $V/inputs.sha256
xargs stat -c '%s %n' < $V/inputs.list > $V/inputs.sizes.txt
# compare with the run 001 report: merged BAMs and the reads
M=$R/RetroDetector/docs/dev/run-reports/001/provenance
( cd $R1 && grep -E 'A4xISO1_F1/(genome|transcriptome)/long/' $M/counts/merged_bams.sha256 | sha256sum -c - ) | tee $V/check.merged_bams.txt
( cd $R1/Downloads && grep 'SRR10238607.fastq.gz' $M/inputs/downloads.sha256 | sha256sum -c - ) | tee $V/check.reads.txt
echo SETUP_DONE
