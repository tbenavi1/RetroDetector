#!/bin/bash
#SBATCH --job-name=rd019_env
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run019/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run019/hpc/slurm/%x-%j.err
# Run specification 019: the two environments of the run, before its first job. Written by the HPC agent.
#
# The specification names the tools "as run 010 recorded them" and reads nothing of run 010 but its
# report. So the two environments are made new, from the two lists of package files that run 010
# wrote (provenance/environment/*.explicit.txt of run report 010, in the checkout): Python 3.12 in one,
# samtools 1.16.1 and bwa 0.7.17 in the other. retrodetector is not installed: the steps run it from
# the checkout by PYTHONPATH. This job reads no input of the run and makes no file under work/.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run019
C=$R/RetroDetector
RUN_COMMIT=467e0c30d86348699a39f6e1f24b6660c0370e37   # typed from the message that starts the run
REP10=$C/docs/dev/run-reports/010/provenance/environment
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$CONDA_ROOT/condabin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export CONDA_PKGS_DIRS=$R/conda-pkgs TMPDIR=$R/tmp PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 LC_ALL=C
source $CONDA_ROOT/etc/profile.d/conda.sh
date -Is; hostname
test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"
test -z "$(git -C $C status --porcelain --untracked-files=no)"
test ! -e $R/env
test ! -e $R/tools
E=$R/hpc/run/environment
for name in env tools; do
    { echo '@EXPLICIT'; grep '^https://' $REP10/$name.explicit.txt; } > $E/$name.asked.txt
done
set -x
conda create -y -q -p $R/env --file $E/env.asked.txt
conda create -y -q -p $R/tools --file $E/tools.asked.txt
set +x
for name in env tools; do
    mamba list -p $R/$name --explicit > $E/$name.explicit.txt
    mamba list -p $R/$name > $E/$name.list.txt
    # the package files are those of run 010, name for name
    diff <(grep '^https://' $REP10/$name.explicit.txt | sort) <(grep '^https://' $E/$name.explicit.txt | sort)
done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
which python samtools bwa git | tee $E/which.txt
{ echo "commit: $(git -C $C rev-parse HEAD)"; echo "python: $(python --version)"
  echo "samtools: $(samtools --version | head -2 | tr '\n' ' ')"
  echo "bwa: $(bwa 2>&1 | grep -i '^Version' || true)"; echo "git: $(git --version)"
  echo "retrodetector installed: $(python -c 'import importlib.util as u; print(u.find_spec("retrodetector") is not None)')"
  echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"; echo "kernel: $(uname -srm)"; echo "conda: $(conda --version)"; } | tee $E/versions.txt
test "$(samtools --version | sed -n 1p)" = "samtools 1.16.1"
test "$(samtools --version | sed -n 2p)" = "Using htslib 1.21"
bwa 2>&1 | grep -q '^Version: 0.7.17-r1188$'
grep -q '^retrodetector installed: False$' $E/versions.txt
test -z "$(git -C $C status --porcelain --untracked-files=no)"
date -Is; echo ENV_DONE
