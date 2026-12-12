# Run specification 014: settings and helpers shared by the four job scripts. Sourced before the lines that the
# specification asks for, since those lines need C. Written by the HPC agent. Nothing here changes an option of
# samtools or of the script of the specification.
R=/scratch/rranallo-benavidez/retrodetector-work/run014
C=$R/RetroDetector
R1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector
RECORDS_L=/scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv
ROWS_L=/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv
TX_BAM=$R1/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam
GENOME_L=/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam
RECORDS_S=/scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv
W10=/scratch/rranallo-benavidez/retrodetector-work/run010/work
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
JOB=${SLURM_JOB_ID:-none}
echo "host=$(hostname) job=$JOB threads=$THREADS start=$(date -Is)" >&2
mkdir -p $R/work/logs
cd $R/work

said() {  # the file with the standard error of a python command: print it, and end the job if the command failed
    local code=$1 file=$2
    cat $file >&2
    if [ $code -ne 0 ]; then
        echo "the command ended with status $code; its standard error is $file" >&2
        exit $code
    fi
}

sizes() {  # path, bytes, lines, and SHA-256 of every file that this job wrote with the given prefixes
    local f
    for f in $(ls "$@" | LC_ALL=C sort); do
        printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
    done
}

need_S() {  # end the job when the job of the checks did not find the files of part S as their reports give them
    if [ "$(cat logs/part_S.inputs.txt 2> /dev/null)" != "ok" ]; then
        echo "part S is left out: $(cat logs/part_S.inputs.txt 2> /dev/null || echo 'the job of the checks wrote no result')" >&2
        exit 1
    fi
}

begin() {  # the tools, and the trace of the shell from here on
    which python samtools; python --version; samtools --version | head -2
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
