#!/bin/bash
#SBATCH --job-name=rd007_setup
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/%x-%j.err
# Run specification 007: build a fresh environment and install retrodetector at the checked-out commit.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run007
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$CONDA_ROOT/condabin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export CONDA_PKGS_DIRS=$R/conda-pkgs PIP_CACHE_DIR=$R/tmp/pip-cache TMPDIR=$R/tmp PYTHONNOUSERSITE=1
source $CONDA_ROOT/etc/profile.d/conda.sh
date -Is; hostname
set -x
# Two environments, as in runs 004 and 005: samtools 1.16.1 needs zlib below 1.3 and minimap2 2.31 needs libzlib
# 1.3.2 or later, so one environment cannot be solved (run 004, job 41614215).
conda create -y -q -p $R/env --override-channels -c conda-forge -c bioconda python=3.12 pip minimap2=2.31
conda create -y -q -p $R/tools --override-channels -c conda-forge -c bioconda samtools=1.16.1 bwa=0.7.17
conda activate $R/env
export PATH=$PATH:$R/tools/bin
cd $R/RetroDetector
python -m pip install -e ".[dev]"
python -m pip install mappy==2.31
set +x
{ echo "commit: $(git rev-parse HEAD)"; echo "tracked changes: [$(git status --porcelain --untracked-files=no)]"
  echo "python: $(python --version)"; echo "pip: $(pip --version)"; echo "retrodetector: $(retrodetector --version)"
  echo "mappy: $(python -c 'import mappy; print(mappy.__version__)')"
  echo "minimap2: $(minimap2 --version)"; echo "samtools: $(samtools --version | head -2 | tr '\n' ' ')"
  echo "bwa: $(bwa 2>&1 | grep -i '^Version' || true)"
  echo "pytest: $(python -m pytest --version 2>&1)"
  echo "time: $(/usr/bin/time --version 2>&1 | head -1)"
  echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"; echo "kernel: $(uname -srm)"; echo "conda: $(conda --version)"; } | tee $R/hpc/run/environment/versions.txt
mamba list -p $R/env --explicit > $R/hpc/run/environment/env.explicit.txt
mamba list -p $R/env > $R/hpc/run/environment/env.list.txt
mamba list -p $R/tools --explicit > $R/hpc/run/environment/tools.explicit.txt
mamba list -p $R/tools > $R/hpc/run/environment/tools.list.txt
which python retrodetector minimap2 samtools bwa | tee $R/hpc/run/environment/which.txt
pip freeze > $R/hpc/run/environment/pip-freeze.txt
date -Is; echo SETUP_DONE
