#!/bin/bash
#SBATCH --job-name=rd013_setup
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run013/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run013/hpc/slurm/%x-%j.err
# Run specification 013: a fresh environment with Python and nothing else, samtools 1.16.1 in an
# environment of its own, as in run 010, and the second checkout. The package is run from the two
# checkouts by PYTHONPATH, as the specification says, so it is not installed.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run013
C=$R/RetroDetector
CB=$R/RetroDetector-before
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$CONDA_ROOT/condabin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export CONDA_PKGS_DIRS=$R/conda-pkgs TMPDIR=$R/tmp PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
source $CONDA_ROOT/etc/profile.d/conda.sh
date -Is; hostname
set -x
conda create -y -q -p $R/env --override-channels -c conda-forge python=3.12
conda create -y -q -p $R/tools --override-channels -c conda-forge -c bioconda samtools=1.16.1
# the second checkout, as the specification gives it, outside the first
git -C $C worktree add $CB c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
conda activate $R/env
export PATH=$PATH:$R/tools/bin
set +x
{ echo "commit of C: $(git -C $C rev-parse HEAD)"; echo "status of C: [$(git -C $C status --porcelain)]"
  echo "commit of CB: $(git -C $CB rev-parse HEAD)"; echo "status of CB: [$(git -C $CB status --porcelain)]"
  echo "worktrees: $(git -C $C worktree list | tr '\n' ';')"
  echo "python: $(python --version)"
  echo "retrodetector installed: $(python -c 'import importlib.util; print("yes" if importlib.util.find_spec("retrodetector") else "no")')"
  echo "samtools: $(samtools --version | head -2 | tr '\n' ' ')"
  echo "git: $(git --version)"
  echo "time: $(/usr/bin/time --version 2>&1 | head -1)"
  echo "coreutils: $(sha256sum --version | head -1)"
  echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"; echo "kernel: $(uname -srm)"; echo "conda: $(conda --version)"; } | tee $R/hpc/run/environment/versions.txt
mamba list -p $R/env --explicit > $R/hpc/run/environment/env.explicit.txt
mamba list -p $R/env > $R/hpc/run/environment/env.list.txt
mamba list -p $R/tools --explicit > $R/hpc/run/environment/tools.explicit.txt
mamba list -p $R/tools > $R/hpc/run/environment/tools.list.txt
which python samtools git | tee $R/hpc/run/environment/which.txt
date -Is; echo SETUP_DONE
