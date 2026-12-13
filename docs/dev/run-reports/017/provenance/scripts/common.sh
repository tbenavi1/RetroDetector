# Run specification 017: settings and helpers shared by the job scripts. Sourced before the lines that the
# specification asks for, since those lines need C. Written by the HPC agent. Nothing here changes an option of
# a script of the checkout.
R=/scratch/rranallo-benavidez/retrodetector-work/run017
C=$R/RetroDetector
W15=/scratch/rranallo-benavidez/retrodetector-work/run015/work
ROWS=/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv
ROWS13=/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
JOB=${SLURM_JOB_ID:-none}
echo "host=$(hostname) job=$JOB threads=$THREADS start=$(date -Is)" >&2
mkdir -p $R/work/logs
cd $R/work

said() {  # status, standard output, standard error of a python command: print both, and end the job if it failed
    local code=$1 out=$2 err=$3
    if [ -n "$out" ]; then cat $out; fi
    cat $err >&2
    if [ $code -ne 0 ]; then
        echo "the command ended with status $code; its standard error is $err" >&2
        exit $code
    fi
}

sizes() {  # path, bytes, lines, and SHA-256 of every file that this job wrote with the given names
    local f
    for f in $(ls "$@" | LC_ALL=C sort); do
        printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
    done
}

begin() {  # the tools, and the trace of the shell from here on
    which python; python --version
    echo "threads $THREADS" > logs/$1.threads.$JOB.txt
    PS4='+ [$(date +%T)] '
    set -x
}

finish() {  # the state of the checkout after the job
    set +x
    (cd $C && git status --porcelain) > logs/$1.checkout-status.$JOB.txt
    (cd $C && git status --porcelain --ignored | grep '^!!' || true) > logs/$1.checkout-ignored.$JOB.txt
    date -Is; echo "DONE $1"
}
