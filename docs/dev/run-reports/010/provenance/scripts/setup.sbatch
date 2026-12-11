#!/bin/bash
#SBATCH --job-name=rd010_setup
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%j.err
# Run specification 010: build a fresh environment and install retrodetector at the checked-out commit.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run010
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$CONDA_ROOT/condabin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export CONDA_PKGS_DIRS=$R/conda-pkgs PIP_CACHE_DIR=$R/tmp/pip-cache TMPDIR=$R/tmp PYTHONNOUSERSITE=1
source $CONDA_ROOT/etc/profile.d/conda.sh
date -Is; hostname
set -x
# Two environments, so that samtools 1.16.1 and bwa 0.7.17 are solved apart from Python, as in run 005.
conda create -y -q -p $R/env --override-channels -c conda-forge python=3.12 pip
conda create -y -q -p $R/tools --override-channels -c conda-forge -c bioconda samtools=1.16.1 bwa=0.7.17
conda activate $R/env
export PATH=$PATH:$R/tools/bin
cd $R/RetroDetector
python -m pip install -e .
set +x
{ echo "commit: $(git rev-parse HEAD)"; echo "tracked changes: [$(git status --porcelain --untracked-files=no)]"
  echo "python: $(python --version)"; echo "pip: $(pip --version)"; echo "retrodetector: $(retrodetector --version)"
  echo "samtools: $(samtools --version | head -2 | tr '\n' ' ')"
  echo "bwa: $(bwa 2>&1 | grep -i '^Version' || true)"
  echo "time: $(/usr/bin/time --version 2>&1 | head -1)"
  echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"; echo "kernel: $(uname -srm)"; echo "conda: $(conda --version)"; } | tee $R/hpc/run/environment/versions.txt
mamba list -p $R/env --explicit > $R/hpc/run/environment/env.explicit.txt
mamba list -p $R/env > $R/hpc/run/environment/env.list.txt
mamba list -p $R/tools --explicit > $R/hpc/run/environment/tools.explicit.txt
mamba list -p $R/tools > $R/hpc/run/environment/tools.list.txt
which python retrodetector samtools bwa | tee $R/hpc/run/environment/which.txt
pip freeze > $R/hpc/run/environment/pip-freeze.txt
date -Is; echo SETUP_DONE
