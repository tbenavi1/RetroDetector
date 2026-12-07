#!/bin/bash
#SBATCH --job-name=rd001_stage
#SBATCH --cpus-per-task=6
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.err
# Run specification 001, step 1: stage the inputs under Downloads/ in the repository root.
set -euo pipefail
REPO=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector
STAGE=/scratch/rranallo-benavidez/retrodetector-work/hpc/staging
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT
ENA=https://ftp.sra.ebi.ac.uk/vol1/fastq
mkdir -p "$REPO/Downloads" "$STAGE"
cd "$REPO/Downloads"
date -Is; hostname; wget --version | head -1

# local name <TAB> source URL
cat > "$STAGE/sources.tsv" <<EOT
ncbi_dmel.genome.fna.gz	$NCBI/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz
ncbi_dmel.transcriptome.fna.gz	$NCBI/GCF_000001215.4_Release_6_plus_ISO1_MT_rna_from_genomic.fna.gz
SRR10728584_1.fastq.gz	$ENA/SRR107/084/SRR10728584/SRR10728584_1.fastq.gz
SRR10728584_2.fastq.gz	$ENA/SRR107/084/SRR10728584/SRR10728584_2.fastq.gz
SRR10238607.fastq.gz	$ENA/SRR102/007/SRR10238607/SRR10238607_subreads.fastq.gz
EOT
wget -nv -O "$STAGE/ncbi_md5checksums.txt" "$NCBI/md5checksums.txt"

fetch() {
  local out=$1 url=$2
  if [ -s "$out" ]; then echo "have $out"; return 0; fi
  wget -c -nv --tries=30 --waitretry=30 --read-timeout=120 -O "$out.part" "$url" && mv "$out.part" "$out"
}
pids=()
while IFS=$'\t' read -r out url; do fetch "$out" "$url" & pids+=($!); done < "$STAGE/sources.tsv"
rc=0; for p in "${pids[@]}"; do wait "$p" || rc=1; done
[ $rc -eq 0 ] || { echo "DOWNLOAD FAILED"; exit 1; }
date -Is; ls -l

cut -f1 "$STAGE/sources.tsv" | xargs -P 5 -I{} sh -c 'md5sum {} > '"$STAGE"'/{}.md5; sha256sum {} > '"$STAGE"'/{}.sha256; stat -c "%n\t%s" {} > '"$STAGE"'/{}.size'
for f in SRR10728584_1.fastq.gz SRR10728584_2.fastq.gz SRR10238607.fastq.gz; do
  ( zcat "$f" | awk 'NR%4==2{n++; b+=length($0)} END{printf "%s\t%d\t%d\n", F, n, b}' F="$f" > "$STAGE/$f.readcount"; zcat "$f" | head -4 | cut -c1-200 > "$STAGE/$f.head" || true ) &
done
for f in ncbi_dmel.genome.fna.gz ncbi_dmel.transcriptome.fna.gz; do
  printf '%s\t%d\n' "$f" "$(zcat "$f" | grep -c '^>')" > "$STAGE/$f.seqcount"
done
wait
cat "$STAGE"/*.md5 "$STAGE"/*.sha256 "$STAGE"/*.size "$STAGE"/*.readcount "$STAGE"/*.seqcount
date -Is; echo STAGE_DONE
