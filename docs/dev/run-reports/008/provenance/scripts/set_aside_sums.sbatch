#!/bin/bash
#SBATCH --job-name=rd008_set_aside
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.err
# Run specification 008: the files of the run directory that are not under fastq/ and hold bytes
# of a FASTQ file of the archive. They stay on the cluster and are listed like the files of
# fastq/: path, size, MD5, SHA-256.
#   set-aside/NAME.checksum_differs   a file as the correction left it, with the bytes of the
#                                     archive's table and another MD5. It is no file of the archive.
#   set-aside/NAME.checksum_differs.second   the copy that was fetched in ranges, which had another MD5 too
#   fetch-ranges/NAME.range.K         one byte range of a file that was fetched again in ranges
# It takes checksums of whole files and their sizes. It decompresses nothing and reads no read.
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
{
printf 'path\tbytes\tmd5\tsha256\n'
for f in set-aside/*.checksum_differs set-aside/*.checksum_differs.second fetch-ranges/*; do
    if [ ! -s $f ]; then continue; fi    # the empty .piece files of the fetch
    printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(md5sum $f | cut -d ' ' -f 1)" "$(sha256sum $f | cut -d ' ' -f 1)"
done
} > logs/set_aside.tsv
cat logs/set_aside.tsv
ls -l set-aside fetch-ranges > logs/set_aside.ls.txt
du -sb set-aside fetch-ranges fastq . | tee logs/bytes_on_scratch.all.txt
(cd $C && git status --porcelain) > logs/set_aside.checkout-status.txt
set +x; date -Is; echo "SET_ASIDE_DONE"
