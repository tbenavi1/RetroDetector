#!/bin/bash
#SBATCH --job-name=rd002_setup
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run002/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run002/hpc/slurm/%x-%j.err
# Run specification 002: build the environment, install retrodetector, download and checksum the inputs.
# Attempt 2: ftp.ebi.ac.uk refused connections for three GENCODE files during four parallel downloads (job 41580901),
# so downloads are now serial with more retries. Files already present are kept.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run002
ENVP=$R/env
CONDA_ROOT=/tgen_labs/barthel/software/miniforge3_new
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$CONDA_ROOT/condabin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export CONDA_PKGS_DIRS=/scratch/rranallo-benavidez/retrodetector-work/conda-pkgs
source $CONDA_ROOT/etc/profile.d/conda.sh
date -Is; hostname
if [ ! -x "$ENVP/bin/retrodetector" ]; then
  conda create -y -q -p "$ENVP" --override-channels -c conda-forge -c bioconda python=3.12 pip samtools minimap2
  conda activate "$ENVP"
  cd "$R/RetroDetector"; python -m pip install -e .
else
  conda activate "$ENVP"
fi
cd "$R/RetroDetector"
{ echo "commit: $(git rev-parse HEAD)"; echo "tracked changes: [$(git status --porcelain --untracked-files=no)]"
  echo "python: $(python --version)"; echo "pip: $(pip --version)"; echo "retrodetector: $(retrodetector --version)"
  echo "samtools: $(samtools --version | head -1)"; echo "minimap2: $(minimap2 --version)"
  echo "os: $(. /etc/os-release; echo "$PRETTY_NAME")"; echo "kernel: $(uname -srm)"; echo "conda: $(conda --version)"; } | tee "$R/work/versions.txt"
conda list -p "$ENVP" --explicit > "$R/work/env.explicit.txt"; pip freeze > "$R/work/pip-freeze.txt"

NF=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT
NH=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14
EM=https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-63
EP=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current
GC=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release
cd "$R/work/inputs"
# local path <TAB> URL   (provider checksum files are kept beside the data)
cat > sources.tsv <<EOT
ncbi_fly/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz	$NF/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz
ncbi_fly/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gff.gz	$NF/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gff.gz
ncbi_fly/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz	$NF/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz
ncbi_fly/md5checksums.txt	$NF/md5checksums.txt
ncbi_fly/README.txt	$NF/README.txt
ensembl_fly/Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa.gz	$EM/fasta/drosophila_melanogaster/dna/Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa.gz
ensembl_fly/CHECKSUMS.dna	$EM/fasta/drosophila_melanogaster/dna/CHECKSUMS
ensembl_fly/Drosophila_melanogaster.BDGP6.54.63.gtf.gz	$EM/gtf/drosophila_melanogaster/Drosophila_melanogaster.BDGP6.54.63.gtf.gz
ensembl_fly/CHECKSUMS.gtf	$EM/gtf/drosophila_melanogaster/CHECKSUMS
ensembl_fly/Drosophila_melanogaster.BDGP6.54.63.gff3.gz	$EM/gff3/drosophila_melanogaster/Drosophila_melanogaster.BDGP6.54.63.gff3.gz
ensembl_fly/CHECKSUMS.gff3	$EM/gff3/drosophila_melanogaster/CHECKSUMS
gencode_human/GRCh38.primary_assembly.genome.fa.gz	$GC/GRCh38.primary_assembly.genome.fa.gz
gencode_human/gencode.v50.primary_assembly.annotation.gtf.gz	$GC/gencode.v50.primary_assembly.annotation.gtf.gz
gencode_human/gencode.v50.primary_assembly.annotation.gff3.gz	$GC/gencode.v50.primary_assembly.annotation.gff3.gz
gencode_human/MD5SUMS	$GC/MD5SUMS
ncbi_human/GCF_000001405.40_GRCh38.p14_genomic.fna.gz	$NH/GCF_000001405.40_GRCh38.p14_genomic.fna.gz
ncbi_human/GCF_000001405.40_GRCh38.p14_genomic.gff.gz	$NH/GCF_000001405.40_GRCh38.p14_genomic.gff.gz
ncbi_human/md5checksums.txt	$NH/md5checksums.txt
ncbi_human/README.txt	$NH/README.txt
ensembl_plants/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz	$EP/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz
ensembl_plants/CHECKSUMS.dna	$EP/fasta/arabidopsis_thaliana/dna/CHECKSUMS
ensembl_plants/Arabidopsis_thaliana.TAIR10.63.gff3.gz	$EP/gff3/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.63.gff3.gz
ensembl_plants/CHECKSUMS.gff3	$EP/gff3/arabidopsis_thaliana/CHECKSUMS
EOT
mkdir -p ncbi_fly ensembl_fly gencode_human ncbi_human ensembl_plants
fetch() { local out=$1 url=$2; [ -s "$out" ] && { echo "have $out"; return 0; }
  wget -c -nv --tries=60 --waitretry=60 --retry-connrefused --read-timeout=120 -O "$out.part" "$url" && mv "$out.part" "$out"; }
export -f fetch
rc=0
while IFS=$'\t' read -r out url; do echo "$out $url"; done < sources.tsv | xargs -P 1 -n 2 bash -c 'fetch "$0" "$1"' || rc=1
[ $rc -eq 0 ] || { echo DOWNLOAD FAILED; exit 1; }
find . -name '*.gz' | sort | xargs -P 4 -I{} sh -c 'sha256sum {} > {}.sha256; md5sum {} > {}.md5'
: > manifest.tsv
while IFS=$'\t' read -r out url; do case $out in *.gz)
  printf '%s\t%s\t%s\t%s\t%s\n' "$out" "$(stat -c %s "$out")" "$(cut -d' ' -f1 "$out.sha256")" "$(cut -d' ' -f1 "$out.md5")" "$url" >> manifest.tsv;; esac; done < sources.tsv
cat manifest.tsv
echo "== provider checksums"
grep -E '_genomic\.(fna|gff|gtf)\.gz' ncbi_fly/md5checksums.txt ncbi_human/md5checksums.txt
grep -E 'primary_assembly.annotation.g|GRCh38.primary_assembly.genome.fa.gz' gencode_human/MD5SUMS
for f in ensembl_fly/Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa.gz ensembl_fly/Drosophila_melanogaster.BDGP6.54.63.gtf.gz ensembl_fly/Drosophila_melanogaster.BDGP6.54.63.gff3.gz ensembl_plants/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz ensembl_plants/Arabidopsis_thaliana.TAIR10.63.gff3.gz; do echo "$f sum: $(sum "$f")"; done
grep -H -E 'toplevel.fa.gz|\.63\.(gtf|gff3)\.gz' ensembl_fly/CHECKSUMS.* ensembl_plants/CHECKSUMS.* | grep -v -E 'dna_(rm|sm)|chr\.|chromosome|primary_assembly'
date -Is; echo SETUP_DONE
