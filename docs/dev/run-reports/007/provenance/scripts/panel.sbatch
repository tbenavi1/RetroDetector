#!/bin/bash
#SBATCH --job-name=rd007_panel
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run007/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/%x-%j.err
# Run specification 007, steps F, G, and H: the three comparisons with the panel, each run once.
# Submitted by hand after steps 0 to E have passed and the freeze record of step E has been written
# into the report (hpc/report/freeze-record.md).
# The commands of each step are those of the specification. An error ends the script (set -e).
# Added by the HPC agent, and nothing else:
#   - before step F: the script stops unless the job of steps 0 to E wrote its last line, the freeze
#     record exists, and every file named in logs/rule.sha256 and logs/compared.sha256 still has
#     the digest recorded there. The digest of the freeze record as it stands is written to the log.
#   - the lines that say which step starts, and the lines that record seconds
set -euo pipefail
mkdir -p rows summary control places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
SETTINGS="k11_w3 k13_w5"
R3=/scratch/rranallo-benavidez/retrodetector-work/run003/work
R4=/scratch/rranallo-benavidez/retrodetector-work/run004/work
R5=/scratch/rranallo-benavidez/retrodetector-work/run005/work
source /scratch/rranallo-benavidez/retrodetector-work/run007/hpc/scripts/common.sh
J=$R5/ann/fly/fly.junctions.tsv
SUPPORT3=$R3/replay/ont_run001/ont_run001.junction_support.tsv
J3=$R3/legacy.junctions.tsv
FINAL1=$REP1/result-files/retrogenes/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.retrogenes.final.results.tsv
FREEZE=$R/hpc/report/freeze-record.md
STEPS=${STEPS:-"F G H"}
echo "STEPS=[$STEPS]"

if ! grep -q '^MAIN_DONE steps: 0 A B C D E$' logs/main.done.*.txt; then
    echo "steps 0 to E have not all passed" >&2
    exit 1
fi
if [ ! -s "$FREEZE" ]; then
    echo "the freeze record has not been written" >&2
    exit 1
fi
sha256sum "$FREEZE" | tee logs/panel.freeze-record.sha256
ls -l --time-style=full-iso "$FREEZE" | tee -a logs/panel.freeze-record.sha256
[ "$(git -C $C rev-parse HEAD)" = "$(cat logs/commit.txt)" ]
[ -z "$(git -C $C status --porcelain --untracked-files=no)" ]
sha256sum -c logs/rule.sha256
sha256sum -c logs/compared.sha256
if ls panel/* > /dev/null 2>&1; then
    echo "panel/ is not empty: a comparison has been run before" >&2
    exit 1
fi

step_F() {
for setting in $SETTINGS; do
    python $T/bai_panel_match.py rows rows/$setting.ref.junctions.tsv \
        rows/$setting.ref.per_junction.tsv $J panel/truth.$setting \
        --places places/$setting.ref.places.tsv \
        --alleles iso1=alleles/$setting/ref.at_iso1.alleles.tsv \
        --alleles a4=alleles/$setting/ref.at_a4.alleles.tsv \
        --alleles a4old=alleles/$setting/ref.at_a4old.alleles.tsv
done
}

step_G() {
python $T/bai_panel_match.py support $SUPPORT3 $J3 panel/detector.run003
}

step_H() {
python $T/bai_panel_match.py calls $FINAL1 panel/legacy.run001
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/panel.seconds.${SLURM_JOB_ID:-none}.txt; set -x
done
(cd $C && git status --porcelain) > logs/panel.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo "PANEL_DONE steps: $STEPS"
