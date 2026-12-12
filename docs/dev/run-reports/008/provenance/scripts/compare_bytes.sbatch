#!/bin/bash
#SBATCH --job-name=rd008_compare_bytes
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.err
# Run specification 008: where the copies of a file differ, byte by byte, as compressed files.
# cmp stops at the first byte that differs. compare_bytes.py goes on and gives every stretch.
# Nothing is decompressed, nothing is fetched, and no file is changed.
#   - SRR835242_1: the copy that was set aside against the one in fastq/, which has the archive's MD5
#   - SRR835228_2: the copy that was set aside against the one in fastq/. Neither has the archive's MD5.
#   - the MD5 of each range of SRR835228_2 as fetched, and of the same bytes of the copy that was set aside
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
mkdir -p logs/compare-bytes
for name in SRR835242_1.fastq.gz SRR835228_2.fastq.gz; do
    python $R/hpc/scripts/compare_bytes.py fastq/$name set-aside/$name.checksum_differs logs/compare-bytes/$name.stretches.tsv 2> logs/compare-bytes/$name.txt
    cat logs/compare-bytes/$name.txt logs/compare-bytes/$name.stretches.tsv | head -60
done
# the file in fastq/ is the ranges in their order: each range against the same bytes of the file
name=SRR835228_2.fastq.gz
{
printf 'range\tfirst_byte\tbytes\tmd5_of_the_range_as_fetched\tmd5_of_these_bytes_of_fastq\tmd5_of_these_bytes_of_the_copy_set_aside\n'
tail -n +2 logs/refetch-ranges/$name.ranges.tsv | while IFS=$'\t' read -r k first last bytes; do
    printf '%s\t%s\t%s\t%s\t%s\t%s\n' $k $first $bytes "$(md5sum < fetch-ranges/$name.range.$k | cut -d ' ' -f 1)" \
        "$(tail -c +$((first + 1)) fastq/$name | head -c $bytes | md5sum | cut -d ' ' -f 1)" \
        "$(tail -c +$((first + 1)) set-aside/$name.checksum_differs | head -c $bytes | md5sum | cut -d ' ' -f 1)"
done
} > logs/compare-bytes/$name.ranges.md5.tsv
cat logs/compare-bytes/$name.ranges.md5.tsv
set +x; date -Is; echo "COMPARE_BYTES_DONE"
