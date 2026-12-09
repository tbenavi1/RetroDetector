#!/bin/bash
#SBATCH --job-name=rd004_AB
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run004/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run004/hpc/slurm/%x-%j.err
# Run specification 004, steps A (download, after the assembly reports were checked) and B (annotation).
set -euo pipefail
mkdir -p fa ann pilot aln rows summary places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
J=ann/fly/fly.junctions.tsv
TX=ann/fly/fly.multiexon.fa
source /scratch/rranallo-benavidez/retrodetector-work/run004/hpc/scripts/common.sh
mkdir -p downloads
# name <TAB> accession <TAB> FTP directory, written by step A after the reports were checked
while IFS=$'\t' read -r name acc url; do
    base=$(basename $url)
    mkdir -p downloads/$name
    for f in ${base}_genomic.fna.gz md5checksums.txt ${base}_assembly_report.txt ${base}_assembly_stats.txt; do
        if [ ! -s downloads/$name/$f ]; then
            wget -nv --tries=20 --waitretry=30 --retry-connrefused --read-timeout=120 -O downloads/$name/$f.part $url/$f
            mv downloads/$name/$f.part downloads/$name/$f
        fi
    done
    want=$(awk -v f="./${base}_genomic.fna.gz" '$2 == f {print $1}' downloads/$name/md5checksums.txt)
    have=$(md5sum downloads/$name/${base}_genomic.fna.gz | cut -d' ' -f1)
    echo "$name $acc md5 NCBI=$want downloaded=$have" | tee -a logs/stepA.md5.txt
    [ -n "$want" ] && [ "$want" = "$have" ]
    gzip -dc downloads/$name/${base}_genomic.fna.gz > fa/$name.fa
done < reports/ftp_directories.tsv
# ref: the Release 6 file of run 002
echo "e69e907b5e87ce756236dcef93e82001cfd08f1a0ed5f22e36cbbd3a87ebc57d  $REF_GZ" | sha256sum -c -
echo "3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa  $GTF" | sha256sum -c -
gzip -dc $REF_GZ > fa/ref.fa
sha256sum fa/ref.fa fa/iso1.fa fa/a4.fa fa/a4old.fa downloads/*/*_genomic.fna.gz $REF_GZ $GTF | tee logs/stepA.sha256.txt
printf 'name\tsequences\ttotal_length\tn_bases\tsequences_with_n\tother_characters\tlongest_sequence\n' > logs/stepA.fasta_stats.tsv
for a in $ASSEMBLIES; do python $R/hpc/scripts/fasta_stats.py $a fa/$a.fa >> logs/stepA.fasta_stats.tsv; done
cat logs/stepA.fasta_stats.tsv
ls -l fa
echo STEP_A_DONE
# step B
/usr/bin/time -v -o logs/stepB.prepare-annotation.time \
    retrodetector prepare-annotation -g fa/ref.fa -a $GTF -o ann --prefix fly 2>&1 | tee logs/stepB.prepare-annotation.txt
ls -l ann ann/fly || true
# the four numbers of run 002, run B. The specification says to stop if they differ.
python - <<'PY' 2>&1 | tee logs/stepB.check.txt
import json, sys
s = json.load(open("ann/fly/fly.summary.json"))
want = {"transcripts": 35357, "multi_exon_transcripts": 29234, "junctions": 154743, "distinct_introns": 60237}
bad = 0
for key, value in want.items():
    print(key, "expected", value, "found", s.get(key), "same" if s.get(key) == value else "DIFFERS")
    bad += s.get(key) != value
sys.exit(1 if bad else 0)
PY
set +x; date -Is; echo STEP_AB_COMMANDS_DONE
