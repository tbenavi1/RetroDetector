#!/bin/bash
#SBATCH --job-name=rd001_stage
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.err
# Run specification 001, step 1: stage the inputs under Downloads/ in the repository root.
# Attempt 2: ENA (ftp.sra.ebi.ac.uk) refused connections from this cluster, so the reads
# come from the NCBI SRA public bucket on AWS as .sra files, converted with fasterq-dump.
set -euo pipefail
WORK=/scratch/rranallo-benavidez/retrodetector-work
REPO=$WORK/RetroDetector
STAGE=$WORK/hpc/staging
SRA=$WORK/sra
ENVP=$WORK/envs/sra-tools
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT
S3=https://sra-pub-run-odp.s3.amazonaws.com/sra
export CONDA_PKGS_DIRS=$WORK/conda-pkgs
mkdir -p "$REPO/Downloads" "$STAGE" "$SRA/tmp" "$WORK/envs"
date -Is; hostname

source /tgen_labs/barthel/software/miniforge3_new/etc/profile.d/conda.sh
if [ ! -x "$ENVP/bin/fasterq-dump" ]; then
  conda create -y -q -p "$ENVP" --override-channels -c conda-forge -c bioconda sra-tools pigz
fi
conda activate "$ENVP"
fasterq-dump --version; pigz --version
conda list -p "$ENVP" --explicit > "$STAGE/sra-tools-env.explicit.txt"

cat > "$STAGE/sources.tsv" <<EOT
ncbi_dmel.genome.fna.gz	$NCBI/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz
ncbi_dmel.transcriptome.fna.gz	$NCBI/GCF_000001215.4_Release_6_plus_ISO1_MT_rna_from_genomic.fna.gz
SRR10728584.sra	$S3/SRR10728584/SRR10728584
SRR10238607.sra	$S3/SRR10238607/SRR10238607
EOT
# md5 of the .sra objects as reported by https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve
cat > "$STAGE/sra_expected.md5" <<EOT
41f091aec8d103e9661c7d9a61fb45ec  SRR10728584.sra
66515f908913ab319813db1f01687cf2  SRR10238607.sra
EOT
[ -s "$STAGE/ncbi_md5checksums.txt" ] || wget -nv -O "$STAGE/ncbi_md5checksums.txt" "$NCBI/md5checksums.txt"

fetch() {
  local out=$1 url=$2
  if [ -s "$out" ]; then echo "have $out"; return 0; fi
  wget -c -nv --tries=30 --waitretry=30 --retry-connrefused --read-timeout=120 -O "$out.part" "$url" && mv "$out.part" "$out"
}
cd "$REPO/Downloads"
fetch ncbi_dmel.genome.fna.gz "$NCBI/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz"
fetch ncbi_dmel.transcriptome.fna.gz "$NCBI/GCF_000001215.4_Release_6_plus_ISO1_MT_rna_from_genomic.fna.gz"
cd "$SRA"
fetch SRR10728584.sra "$S3/SRR10728584/SRR10728584" & p1=$!
fetch SRR10238607.sra "$S3/SRR10238607/SRR10238607" & p2=$!
wait $p1; wait $p2
date -Is; ls -l "$SRA"
md5sum -c "$STAGE/sra_expected.md5"
sha256sum SRR10728584.sra SRR10238607.sra > "$STAGE/sra.sha256"

for acc in SRR10728584 SRR10238607; do
  if ls "$REPO/Downloads/$acc"*.fastq.gz >/dev/null 2>&1; then echo "have fastq for $acc"; continue; fi
  rm -rf "$SRA/fq_$acc"; mkdir -p "$SRA/fq_$acc"
  fasterq-dump --split-3 --threads 8 --temp "$SRA/tmp" --outdir "$SRA/fq_$acc" "$SRA/$acc.sra"
  ls -l "$SRA/fq_$acc"
  for fq in "$SRA/fq_$acc"/*.fastq; do
    b=$(basename "$fq")
    sha256sum < "$fq" | awk -v n="$b" '{print $1"  "n}' >> "$STAGE/fastq_uncompressed.sha256"
    awk 'NR%4==2{n++; b+=length($0)} END{printf "%s\t%d\t%d\n", F, n, b}' F="$b.gz" "$fq" > "$STAGE/$b.gz.readcount"
    head -4 "$fq" | cut -c1-200 > "$STAGE/$b.gz.head"
    pigz -p 8 -c "$fq" > "$REPO/Downloads/$b.gz.part" && mv "$REPO/Downloads/$b.gz.part" "$REPO/Downloads/$b.gz"
    rm "$fq"
  done
  date -Is
done

cd "$REPO/Downloads"
ls -l
ls | xargs -P 5 -I{} sh -c 'md5sum {} > '"$STAGE"'/{}.md5; sha256sum {} > '"$STAGE"'/{}.sha256; stat -c "%n %s" {} > '"$STAGE"'/{}.size'
for f in ncbi_dmel.genome.fna.gz ncbi_dmel.transcriptome.fna.gz; do
  printf '%s\t%d\n' "$f" "$(zcat "$f" | grep -c '^>')" > "$STAGE/$f.seqcount"
done
cat "$STAGE"/*.md5 "$STAGE"/*.sha256 "$STAGE"/*.size "$STAGE"/*.readcount "$STAGE"/*.seqcount
grep -E '_genomic.fna.gz|_rna_from_genomic.fna.gz' "$STAGE/ncbi_md5checksums.txt"
date -Is; echo STAGE_DONE
