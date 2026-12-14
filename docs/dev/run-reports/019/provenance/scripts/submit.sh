#!/bin/bash
# Run specification 019: submit the whole run, once. Written by the HPC agent.
# The order is that of the message that starts the run, and each job waits for the one before it
# with afterok: env (the two environments, no step of the specification), setup (steps A and B),
# rehearsal (step C, steps D to H, step I), the nine lines (steps D to H), and score (step J).
# A job whose dependency cannot be met any more is taken out of the queue by Slurm, so step J
# cannot start unless all nine lines ended without an error.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run019
S=$R/hpc/scripts
test ! -e $R/work
test ! -e $R/hpc/run/jobids.txt
mkdir -p $R/hpc/slurm $R/tmp
mkdir $R/work $R/work/slurm
sub() { sbatch --parsable --kill-on-invalid-dep=yes "$@"; }
env=$(sub $S/env.sbatch)
setup=$(sub --dependency=afterok:$env $S/setup.sbatch)
rehearsal=$(sub --dependency=afterok:$setup --job-name=rd019_rehearsal --export=ALL,LINE=rehearsal $S/line.sbatch)
{ echo "env=$env"; echo "setup=$setup"; echo "rehearsal=$rehearsal"; } > $R/hpc/run/jobids.txt
all=""
for line in 303 306 335 380 399 427 437 714 859; do
    id=$(sub --dependency=afterok:$rehearsal --job-name=rd019_line$line --export=ALL,LINE=$line $S/line.sbatch)
    echo "line$line=$id" >> $R/hpc/run/jobids.txt
    all="$all:$id"
done
score=$(sub --dependency=afterok$all $S/score.sbatch)
echo "score=$score" >> $R/hpc/run/jobids.txt
cat $R/hpc/run/jobids.txt
