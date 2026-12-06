# Sourced by the run-spec-001 job scripts. Builds a clean, recorded environment.
# The submitting shell had an unrelated conda environment (karyoscope) on PATH; it is removed here so
# that tools resolve only from the Snakemake environment, the per-rule conda environments, and the OS.
WORK=/scratch/rranallo-benavidez/retrodetector-work
REPO=$WORK/RetroDetector
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
SMK_ENV=$CONDA_ROOT/envs/snakemake
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*' ) PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$SMK_ENV/bin:$CONDA_ROOT/condabin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export CONDA_PKGS_DIRS=$WORK/conda-pkgs
export LANG=C.UTF-8   # same as the submitting shell; affects the `sort -k1,1` rules
unset LC_ALL
