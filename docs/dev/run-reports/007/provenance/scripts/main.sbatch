#!/bin/bash
#SBATCH --job-name=rd007_main
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run007/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/%x-%j.err
# Run specification 007, steps 0 to E, in the order of the specification, in one script.
# The commands of each step are those of the specification. A check that fails ends the script
# (set -e, and the exit lines of the specification), and no later step runs. Steps F, G, and H are
# in another script, panel.sbatch, which is submitted by hand after the freeze record of step E
# has been written into the report.
# Added by the HPC agent, and nothing else:
#   - the lines that say which step starts, and the lines that record seconds and threads
#   - step 0: the check that the last line of pytest is "590 passed, 3 xfailed", which the notes
#     for this run state in words
#   - step A: the check that twelve files are "same", which the specification states in words
#   - step E: the check of the digest of the panel's SHA256SUMS, which the specification states in words
#   - STEPS, which names the steps to run (all of them by default)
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
STEPS=${STEPS:-"0 A B C D E"}
echo "threads $THREADS" > logs/main.threads.${SLURM_JOB_ID:-none}.txt
echo "STEPS=[$STEPS]"
which minimap2 samtools bwa python; minimap2 --version; samtools --version | head -1
python -c 'import mappy; print("mappy", mappy.__version__)'

step_0() {
cd $C
RETRODETECTOR_REQUIRE_ALIGNERS=1 python -m pytest -q 2>&1 | tee $OLDPWD/logs/step0.pytest.txt
cd -
tail -n 1 logs/step0.pytest.txt
if ! tail -n 1 logs/step0.pytest.txt | grep -q '590 passed, 3 xfailed'; then
    echo "the last line of pytest is not 590 passed, 3 xfailed" >&2
    exit 1
fi
}

step_A() {
for name in $ASSEMBLIES; do
    echo "$R4/fa/$name.fa"
    for setting in $SETTINGS; do
        echo "$R4/aln/$setting.$name.bam"
    done
done > logs/inputs.txt
while read -r path; do
    expected=$(awk -F '\t' -v path="$path" '$1 == path {print $4}' $L4)
    found=$(sha256sum "$path" | cut -d ' ' -f 1)
    if [ -n "$expected" ] && [ "$expected" = "$found" ]; then
        echo "$path same"
    else
        echo "$path DIFFERS"
    fi
done < logs/inputs.txt | tee logs/inputs.check.txt
if grep -q DIFFERS logs/inputs.check.txt; then
    echo "an input is not the file that run 004 reported" >&2
    exit 1
fi
if [ "$(grep -c ' same$' logs/inputs.check.txt)" -ne 12 ]; then
    echo "not twelve files were checked" >&2
    exit 1
fi
sha256sum -c - <<EOF2 | tee logs/inputs.check2.txt
cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1  $J
0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd  $SUPPORT3
4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a  $J3
39682980353f7f49a5622caa950221fed5b1726c57e5bb13855362c3ad98a04b  $FINAL1
EOF2
awk -F '\t' -v path="$J" '$1 == path' $L5 | tee logs/inputs.junction_table_in_L5.txt
}

step_B() {
for setting in $SETTINGS; do
    for a in $ASSEMBLIES; do
        annotated=""
        if [ $a = ref ]; then annotated="--annotated-assembly"; fi
        samtools view -h $R4/aln/$setting.$a.bam \
            | /usr/bin/time -v -o logs/$setting.$a.junctions.time \
                python $T/assembly_junctions.py $J rows/$setting.$a $annotated
        python $S4/junction_table_summary.py $J rows/$setting.$a.junctions.tsv summary/$setting.$a
    done
done
python - <<EOF2
import json, sys
wrong = 0
for setting in "$SETTINGS".split():
    for a in "$ASSEMBLIES".split():
        new = json.load(open(f"rows/{setting}.{a}.summary.json"))
        old = json.load(open(f"$REP5/rows/{setting}.{a}.summary.json"))
        same = all(new[key] == old[key] for key in ("records", "alignments", "rows", "rows_by_state"))
        rule = (new["short_exon"], new["short_terminal_exon"]) == (22, 20)
        aside = (new["junctions_set_aside"], new["junctions_set_aside_unknown"]) == (892, 0)
        wrong += not (same and rule and aside)
        print(setting, a, "same rows as run 005" if same else "ROWS DIFFER FROM RUN 005",
              "" if rule else "AND THE RULE IS NOT 22 AND 20",
              "" if aside else "AND THE JUNCTIONS SET ASIDE ARE NOT 892 WITH 0 UNKNOWN")
        print("   set aside:", new["junctions_set_aside"], "junctions,", new["rows_set_aside"], "rows,",
              "unknown:", new["junctions_set_aside_unknown"])
        print("   rows not set aside:", new["rows_by_state_not_set_aside"])
sys.exit(1 if wrong else 0)
EOF2
}

step_C() {
for setting in $SETTINGS; do
    python $B/short_exon_rules.py rows/$setting.ref.per_junction.tsv \
        summary/$setting.ref.control.tsv rows/$setting.ref.junctions.tsv \
        --rule 22:20 --out control/$setting.ref.tsv
    if ! cmp <(tail -n 1 control/$setting.ref.tsv) <(awk -F '\t' '$1 == 22 && $2 == 20' $B/short_exon_rules/$setting.ref.tsv); then
        echo "$setting: the line for 22 and 20 differs from the committed one" >&2
        exit 1
    fi
    echo "$setting: the line for 22 and 20 is the committed one"
done
python - <<EOF2
import csv, sys
RIGHT = ("exact", "exact_after_shift", "uninformative")
wrong = 0
for setting in "$SETTINGS".split():
    with open(f"$B/short_exon_rules/{setting}.ref.tsv") as handle:
        lines = [line for line in handle if not line.startswith("#")]
    (rule,) = [row for row in csv.DictReader(lines, delimiter="\t")
               if (row["short_exon"], row["short_terminal_exon"]) == ("22", "20")]
    with open(f"rows/{setting}.ref.per_junction.tsv") as handle:
        junctions = list(csv.DictReader(handle, delimiter="\t"))
    flag = {(row["transcript_id"], row["junction_index"]): row["set_aside"] for row in junctions}
    last = {}
    for row in junctions:
        last[row["transcript_id"]] = max(last.get(row["transcript_id"], 0), int(row["junction_index"]))
    differing = []
    for row in junctions:
        index = int(row["junction_index"])
        short = (int(row["left_exon_length"]) < (20 if index == 1 else 22)
                 or int(row["right_exon_length"]) < (20 if index == last[row["transcript_id"]] else 22))
        if (row["set_aside"] == "short_adjacent_exon") != short:
            differing.append((row["transcript_id"], row["junction_index"]))
    with open(f"summary/{setting}.ref.control.tsv") as handle:
        not_right = [(row["transcript_id"], row["junction_index"])
                     for row in csv.DictReader(handle, delimiter="\t") if row["outcome"] not in RIGHT]
    found = {
        "set_aside_junctions": sum(value == "short_adjacent_exon" for value in flag.values()),
        "set_aside_unknown": sum(value == "unknown" for value in flag.values()),
        "set_aside_not_right": sum(flag[where] == "short_adjacent_exon" for where in not_right),
        "counted_not_right": sum(flag[where] == "." for where in not_right),
    }
    same = all(found[name] == int(rule[name]) for name in found) and not differing
    wrong += not same
    print(setting, found, "the flags that were written are the rule" if same
          else "THE FLAGS THAT WERE WRITTEN ARE NOT WHAT THE RULE COUNTS")
    print("   junctions whose flag is not the rule of 22 and 20 for their two exons:",
          len(differing), differing[:10])
sys.exit(1 if wrong else 0)
EOF2
}

step_D() {
for setting in $SETTINGS; do
    mkdir -p flanks/$setting alleles/$setting
    for a in $ASSEMBLIES; do
        python $T/locus_alleles.py places rows/$setting.$a.junctions.tsv $R4/fa/$a.fa \
            places/$setting.$a --name $a 2> logs/$setting.$a.places.txt
        cat logs/$setting.$a.places.txt
    done
    flanks_start=$(date +%s)
    for a in $ASSEMBLIES; do
        for b in $ASSEMBLIES; do
            minimap2 -a --eqx -x asm20 -s 100 -P -t $THREADS $R4/fa/$b.fa \
                places/$setting.$a.flanks.fa > flanks/$setting/$a.on_$b.sam
        done
    done
    echo "$setting flank alignments: $(($(date +%s) - flanks_start)) seconds, $THREADS threads" | tee logs/$setting.flanks.seconds.txt
    for a in $ASSEMBLIES; do
        for b in $ASSEMBLIES; do
            if [ $a = $b ]; then continue; fi
            annotation=""
            if [ $b = ref ]; then annotation="--annotation $J"; fi
            python $T/locus_alleles.py compare places/$setting.$a.places.tsv \
                alleles/$setting/$a.at_$b \
                --own-sam flanks/$setting/$a.on_$a.sam --other-sam flanks/$setting/$a.on_$b.sam \
                --source-assembly $R4/fa/$a.fa --other-assembly $R4/fa/$b.fa \
                --other-junctions rows/$setting.$b.junctions.tsv \
                --other-places places/$setting.$b.places.tsv $annotation
        done
    done
done
for a in $ASSEMBLIES; do
    python $S4/compare_places.py places/k11_w3.$a.places.tsv places/k13_w5.$a.places.tsv \
        places/k11_w3_vs_k13_w5.$a.not_set_aside --not-set-aside
done
}

step_E() {
git -C $C rev-parse HEAD | tee logs/commit.txt
sha256sum $T/bai_panel_match.py $T/bai-panel-matching.md $T/bai-panel-curation/SHA256SUMS | tee logs/rule.sha256
sha256sum rows/k11_w3.ref.junctions.tsv rows/k13_w5.ref.junctions.tsv \
    rows/k11_w3.ref.per_junction.tsv rows/k13_w5.ref.per_junction.tsv \
    places/k11_w3.ref.places.tsv places/k13_w5.ref.places.tsv \
    alleles/k11_w3/ref.at_iso1.alleles.tsv alleles/k11_w3/ref.at_a4.alleles.tsv \
    alleles/k11_w3/ref.at_a4old.alleles.tsv alleles/k13_w5/ref.at_iso1.alleles.tsv \
    alleles/k13_w5/ref.at_a4.alleles.tsv alleles/k13_w5/ref.at_a4old.alleles.tsv \
    $J $SUPPORT3 $J3 $FINAL1 \
    | tee logs/compared.sha256
if ! grep -q "^9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c  $T/bai-panel-curation/SHA256SUMS\$" logs/rule.sha256; then
    echo "the digest of the panel's SHA256SUMS is not the one that the specification names" >&2
    exit 1
fi
echo "the digest of the panel's SHA256SUMS is the one that the specification names"
(cd $C && git status --porcelain) > logs/stepE.checkout-status.txt
date -Is | tee logs/stepE.written_at.txt
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/main.seconds.${SLURM_JOB_ID:-none}.txt; set -x
done
(cd $C && git status --porcelain) > logs/main.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo "MAIN_DONE steps: $STEPS" | tee logs/main.done.${SLURM_JOB_ID:-none}.txt
