#!/bin/bash
# Run specification 019: the second submission. Written by the HPC agent. NOT run until Rhyker says so.
#
# The first submission (hpc/run/jobids.txt) ended before any step of the specification: the job of
# the two environments, which is mine and no step, built both environments and then ended on its
# last check of the version of bwa ("bwa 2>&1 | grep -q ..." under pipefail: bwa without arguments
# ends with 1). Slurm then took the twelve jobs after it out of the queue before any of them started.
#
# This submits the same three job scripts, unchanged, in the same order with afterok. The environment
# job is not run again: both environments are there, and the first block of every job tests the tools.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run019
S=$R/hpc/scripts
test ! -e $R/hpc/run/jobids.second-submission.txt
( cd $R && sha256sum --quiet -c hpc/run/scripts.before-submission.sha256 )   # the scripts are those of the first submission
test "$(find $R/work | sort | tr '\n' ' ')" = "$R/work $R/work/slurm "        # nothing of the run exists
test -x $R/env/bin/python && test -x $R/tools/bin/samtools && test -x $R/tools/bin/bwa
sub() { sbatch --parsable --kill-on-invalid-dep=yes "$@"; }
out=$R/hpc/run/jobids.second-submission.txt
setup=$(sub $S/setup.sbatch)
rehearsal=$(sub --dependency=afterok:$setup --job-name=rd019_rehearsal --export=ALL,LINE=rehearsal $S/line.sbatch)
{ echo "setup=$setup"; echo "rehearsal=$rehearsal"; } > $out
all=""
for line in 303 306 335 380 399 427 437 714 859; do
    id=$(sub --dependency=afterok:$rehearsal --job-name=rd019_line$line --export=ALL,LINE=$line $S/line.sbatch)
    echo "line$line=$id" >> $out
    all="$all:$id"
done
score=$(sub --dependency=afterok$all $S/score.sbatch)
echo "score=$score" >> $out
cat $out
