#!/bin/bash
#SBATCH --job-name=rd012_setup
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run012/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run012/hpc/slurm/%x-%j.err
# Run specification 012: a fresh environment with Python and nothing else, and samtools 1.16.1 in
# an environment of its own, as in runs 003 to 009. The specification says that the script needs
# nothing beyond the standard library and reads the package from the checkout, so the package is
# not installed.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run012
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$CONDA_ROOT/condabin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export CONDA_PKGS_DIRS=$R/conda-pkgs TMPDIR=$R/tmp PYTHONNOUSERSITE=1
source $CONDA_ROOT/etc/profile.d/conda.sh
date -Is; hostname
set -x
conda create -y -q -p $R/env --override-channels -c conda-forge python=3.12
conda create -y -q -p $R/tools --override-channels -c conda-forge -c bioconda samtools=1.16.1
conda activate $R/env
export PATH=$PATH:$R/tools/bin
cd $R/RetroDetector
set +x
{ echo "commit: $(git rev-parse HEAD)"; echo "tracked changes: [$(git status --porcelain --untracked-files=no)]"
  echo "python: $(python --version)"
  echo "retrodetector installed: $(python -c 'import importlib.util; print("yes" if importlib.util.find_spec("retrodetector") else "no")')"
  echo "samtools: $(samtools --version | head -2 | tr '\n' ' ')"
  echo "time: $(/usr/bin/time --version 2>&1 | head -1)"
  echo "coreutils: $(sha256sum --version | head -1)"
  echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"; echo "kernel: $(uname -srm)"; echo "conda: $(conda --version)"; } | tee $R/hpc/run/environment/versions.txt
mamba list -p $R/env --explicit > $R/hpc/run/environment/env.explicit.txt
mamba list -p $R/env > $R/hpc/run/environment/env.list.txt
mamba list -p $R/tools --explicit > $R/hpc/run/environment/tools.explicit.txt
mamba list -p $R/tools > $R/hpc/run/environment/tools.list.txt
which python samtools | tee $R/hpc/run/environment/which.txt
date -Is; echo SETUP_DONE
