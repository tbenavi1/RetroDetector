#!/bin/bash
#SBATCH --job-name=rd002_post
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run002/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run002/hpc/slurm/%x-%j.err
# Run specification 002, steps 8 (repeatability) and 9 (refusal to overwrite), both on run A.
set -uo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run002
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
cd "$R/work"
IFS=$'\t' read -r run genome annotation < <(sed -n 1p runs.tsv)
snap() { ( cd out/A && for f in $(ls | grep -v -E '\.(fai|mmi)$' | sort); do printf '%s  %s  %s\n' "$(sha256sum < "$f" | cut -d' ' -f1)" "$(stat -c '%s %Y' "$f")" "$f"; done ); }
echo "== step 8: repeat A into out/A_repeat"
/usr/bin/time -v retrodetector prepare-annotation --genome "$genome" --annotation "$annotation" \
    --outdir out/A_repeat --prefix A --legacy-tables 2> out/A_repeat.stderr
echo "$?" > out/A_repeat.exitcode; echo "exit code: $(cat out/A_repeat.exitcode)"
( cd out/A && ls | grep -v -E '\.(fai|mmi)$' | sort | xargs sha256sum ) > out/step8.A.sha256
( cd out/A_repeat && ls | sort | xargs sha256sum ) > out/step8.A_repeat.sha256
diff out/step8.A.sha256 out/step8.A_repeat.sha256 > out/step8.sha256.diff; echo "checksum diff exit: $?"; cat out/step8.sha256.diff
diff out/A/A.summary.json out/A_repeat/A.summary.json > out/step8.summary.diff; echo "summary diff exit: $?"; cat out/step8.summary.diff
echo "== step 9: rerun A into out/A without --force"
snap > out/step9.before.txt
retrodetector prepare-annotation --genome "$genome" --annotation "$annotation" \
    --outdir out/A --prefix A --legacy-tables 2> out/step9.stderr
echo "$?" > out/step9.exitcode; echo "exit code: $(cat out/step9.exitcode)"; cat out/step9.stderr
snap > out/step9.after.txt
diff out/step9.before.txt out/step9.after.txt; echo "before/after diff exit: $?"
echo POST_DONE
