#!/bin/bash
#SBATCH --job-name=rd005_main
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run005/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run005/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run005/hpc/slurm/%x-%j.err
# Run specification 005, steps A to I, in the order of the specification, in one script.
# The commands of each step are those of the specification. A check that fails ends the script
# (set -e, and the exit lines of the specification), and no later step runs.
# Added by the HPC agent, and nothing else: the lines that say which step starts, the lines that
# record seconds and threads, and STEPS, which names the steps to run (all of them by default, so
# that a step that has finished need not run again if a later one has to be submitted again).
set -euo pipefail
mkdir -p ann rows summary control places flanks alleles strata diagnosis recheck introns logs
ASSEMBLIES="ref iso1 a4 a4old"
SETTINGS="k11_w3 k13_w5"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
TE=${TE:-}
source /scratch/rranallo-benavidez/retrodetector-work/run005/hpc/scripts/common.sh
STEPS=${STEPS:-"A B C D E F G H I"}
echo "threads $THREADS" > logs/main.threads.${SLURM_JOB_ID:-none}.txt
echo "TE=[$TE] STEPS=[$STEPS]"
which minimap2 samtools python; minimap2 --version; samtools --version | head -1
if [ -n "$TE" ]; then ls -l "$TE"; fi

step_A() {
for name in $ASSEMBLIES; do
    echo "$R4/fa/$name.fa"
    for setting in $SETTINGS; do
        echo "$R4/aln/$setting.$name.bam"
    done
done > logs/inputs.txt
echo "$R4/rows/k11_w3.ref.junctions.tsv" >> logs/inputs.txt
while read -r path; do
    expected=$(awk -F '\t' -v path="$path" '$1 == path {print $4}' $L)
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
}

step_B() {
echo "3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa  $GTF" | sha256sum -c -
/usr/bin/time -v -o logs/stepB.prepare-annotation.time \
    retrodetector prepare-annotation -g $R4/fa/ref.fa -a $GTF -o ann --prefix fly
if ! cmp $TX $R4/ann/fly/fly.multiexon.fa; then
    echo "the transcripts are not those of run 004" >&2
    exit 1
fi
echo "transcripts same"
if ! cut -f 1-9 $J | cmp - $R4/ann/fly/fly.junctions.tsv; then
    echo "the junction table differs from that of run 004 in its first nine columns" >&2
    exit 1
fi
echo "junction table same in its first nine columns"
head -n 1 $J
}

step_C() {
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
python - <<EOF
import json, sys
differ = 0
for setting in "$SETTINGS".split():
    for a in "$ASSEMBLIES".split():
        new = json.load(open(f"rows/{setting}.{a}.summary.json"))
        old = json.load(open(f"$REP4/rows/{setting}.{a}.summary.json"))
        same = all(new[key] == old[key] for key in ("records", "alignments", "rows", "rows_by_state"))
        differ += not same
        print(setting, a, "same rows as run 004" if same else "ROWS DIFFER FROM RUN 004")
        print("   set aside:", new["junctions_set_aside"], "junctions,", new["rows_set_aside"], "rows,",
              "unknown:", new["junctions_set_aside_unknown"])
        print("   rows not set aside:", new["rows_by_state_not_set_aside"])
sys.exit(1 if differ else 0)
EOF
}

step_D() {
for setting in $SETTINGS; do
    python $S/control_by_exon_length.py rows/$setting.ref.per_junction.tsv \
        summary/$setting.ref.control.tsv rows/$setting.ref.junctions.tsv control/$setting.ref
done
}

step_E() {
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
        places/k11_w3_vs_k13_w5.$a
    python $S4/compare_places.py places/k11_w3.$a.places.tsv places/k13_w5.$a.places.tsv \
        places/k11_w3_vs_k13_w5.$a.not_set_aside --not-set-aside
done
}

step_F() {
for setting in $SETTINGS; do
    for a in $ASSEMBLIES; do
        others=""
        for b in $ASSEMBLIES; do
            if [ $a != $b ]; then others="$others --alleles $b=alleles/$setting/$a.at_$b.alleles.tsv"; fi
        done
        python $S/place_strata.py places/$setting.$a.places.tsv ann/fly/fly.transcripts.tsv \
            $R4/fa/$a.fa strata/$setting.$a $others
    done
done
}

step_G() {
for setting in $SETTINGS; do
    for a in $ASSEMBLIES; do
        python $S/flank_diagnosis.py places/$setting.$a.places.tsv \
            flanks/$setting/$a.on_$a.sam diagnosis/$setting.$a
    done
done
}

seeds_of() {
    case $1 in
        k11_w3) echo "-k 11 -w 3" ;;
        k13_w5) echo "-k 13 -w 5" ;;
        *) echo "no seeds for $1" >&2; return 1 ;;
    esac
}

step_H() {
for setting in $SETTINGS; do
    for pair in "a4 ref" "a4 iso1" "ref a4" "iso1 a4"; do
        set -- $pair
        prefix=recheck/$setting.$1.at_$2
        python $S/local_recheck.py prepare alleles/$setting/$1.at_$2.alleles.tsv \
            $R4/fa/$2.fa $TX $prefix 2> $prefix.prepare.txt
        cat $prefix.prepare.txt
        if [ $(grep -c '>' $prefix.targets.fa) -eq 0 ]; then
            echo "$prefix: no such place"
            continue
        fi
        samtools view -h $R4/aln/$setting.$2.bam \
            | python $S/local_recheck.py original $prefix.targets.tsv $J \
                rows/$setting.$2.summary.json $prefix
        passes=$setting
        if [ $setting != k11_w3 ]; then passes="$setting k11_w3"; fi
        for pass in $passes; do
            minimap2 -a -x splice $(seeds_of $pass) --eqx -P -t $THREADS $prefix.targets.fa \
                $prefix.transcripts.fa \
                | python $T/assembly_junctions.py $J $prefix.local_$pass
            python $S/local_recheck.py report $prefix.targets.tsv \
                $prefix.local_$pass.junctions.tsv $prefix.local_$pass \
                --original $prefix.original.tsv
        done
    done
done
}

introns_of() {
    prefix=$1
    if [ $(grep -c '>' $prefix.introns.fa) -eq 0 ]; then
        echo "$prefix: no intron"
        return 0
    fi
    minimap2 -c --eqx -x asm20 -P --no-end-flt -t $THREADS $prefix.introns.fa \
        $prefix.introns.fa > $prefix.each_other.paf
    python $S/paf_coverage.py $prefix.each_other.paf $prefix.introns.fa \
        $prefix.each_other.tsv --not-itself
    if [ -n "$TE" ]; then
        minimap2 -c --eqx -x asm20 -P --no-end-flt -t $THREADS $TE $prefix.introns.fa \
            > $prefix.elements.paf
        python $S/paf_coverage.py $prefix.elements.paf $prefix.introns.fa $prefix.elements.tsv
    else
        echo "$prefix: no library of elements, so no elements.tsv"
    fi
}

step_I() {
for setting in $SETTINGS; do
    python $S/intron_sequences.py alleles/$setting/a4.at_ref.alleles.tsv $J $R4/fa/ref.fa \
        introns/$setting.a4.at_ref
    introns_of introns/$setting.a4.at_ref
    python $S/place_crosswalk.py $REP4/alleles/a4.at_ref.alleles.tsv \
        alleles/$setting/a4.at_ref.alleles.tsv introns/run004_and_$setting.a4.at_ref
done
python $S/intron_sequences.py $REP4/alleles/a4.at_ref.alleles.tsv $J $R4/fa/ref.fa \
    introns/run004.a4.at_ref --legacy-places $REP4/places/k11_w3.a4.places.tsv \
    --legacy-rows $R4/rows/k11_w3.ref.junctions.tsv
introns_of introns/run004.a4.at_ref
# the check of the aligner
python - <<EOF
import random
rng = random.Random(7)
element = "".join(rng.choice("ACGT") for _ in range(1200))
extra = "".join(rng.choice("ACGT") for _ in range(300))
open("introns/check.element.fa", "w").write(f">element\n{element}\n")
open("introns/check.query.fa", "w").write(f">with_300_more\n{element[:600]}{extra}{element[600:]}\n")
EOF
minimap2 -c --eqx -x asm20 -P --no-end-flt introns/check.element.fa introns/check.query.fa \
    > introns/check.paf
python $S/paf_coverage.py introns/check.paf introns/check.query.fa introns/check.tsv
cat introns/check.tsv
}

for step in $STEPS; do
    echo "===== step $step starts $(date -Is) ====="
    SECONDS=0
    step_$step
    echo "===== step $step ended, $SECONDS seconds ====="
    echo "$step $SECONDS" >> logs/steps.seconds.${SLURM_JOB_ID:-none}.txt
done
(cd $C && git status --porcelain) > logs/main.checkout-status.txt
set +x; date -Is; echo MAIN_DONE
