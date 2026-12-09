#!/bin/bash
#SBATCH --job-name=rd004_setup
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.err
# Run specification 004: build the environment and install retrodetector. No assembly is downloaded here.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run004
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$CONDA_ROOT/condabin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export CONDA_PKGS_DIRS=$R/conda-pkgs PIP_CACHE_DIR=$R/tmp/pip-cache TMPDIR=$R/tmp PYTHONNOUSERSITE=1
source $CONDA_ROOT/etc/profile.d/conda.sh
date -Is; hostname
set -x
# Attempt 2. Attempt 1 (job 41614215) asked for one environment and failed in the solver: samtools 1.16.1 needs
# zlib below 1.3 and minimap2 2.31 needs libzlib 1.3.2 or later. So the two older tools get an environment of their own.
conda create -y -q -p $R/env --override-channels -c conda-forge -c bioconda \
    python=3.12 pip minimap2=2.31 ncbi-datasets-cli
conda create -y -q -p $R/tools --override-channels -c conda-forge -c bioconda \
    samtools=1.16.1 bwa=0.7.17
export PATH=$PATH:$R/tools/bin
conda activate $R/env
export PATH=$PATH:$R/tools/bin
cd $R/RetroDetector
python -m pip install -e ".[dev]"
python -m pip install mappy==2.31
set +x
mkdir -p $R/hpc/run/environment
{ echo "commit: $(git rev-parse HEAD)"; echo "tracked changes: [$(git status --porcelain --untracked-files=no)]"
  echo "python: $(python --version)"; echo "pip: $(pip --version)"; echo "retrodetector: $(retrodetector --version)"
  echo "mappy: $(python -c 'import mappy; print(mappy.__version__)')"
  echo "minimap2: $(minimap2 --version)"; echo "samtools: $(samtools --version | head -2 | tr '\n' ' ')"
  echo "bwa: $(bwa 2>&1 | grep -i '^Version' || true)"; echo "datasets: $(datasets --version)"
  echo "pytest: $(python -m pytest --version 2>&1)"
  echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"; echo "kernel: $(uname -srm)"; echo "conda: $(conda --version)"; } | tee $R/hpc/run/environment/versions.txt
mamba list -p $R/env --explicit > $R/hpc/run/environment/env.explicit.txt
mamba list -p $R/env > $R/hpc/run/environment/env.list.txt
mamba list -p $R/tools --explicit > $R/hpc/run/environment/tools.explicit.txt
mamba list -p $R/tools > $R/hpc/run/environment/tools.list.txt
which python minimap2 samtools bwa datasets | tee $R/hpc/run/environment/which.txt
pip freeze > $R/hpc/run/environment/pip-freeze.txt
date -Is; echo SETUP_DONE
