#!/bin/bash
#SBATCH --job-name=rd019_copy
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run019/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run019/hpc/slurm/%x-%j.err
# Run specification 019, "Keep everything of this run": the work directory copied to project storage,
# without index/, rehearsal/, and the folders named rehearsal, and every copy verified by its checksum.
# Written by the HPC agent. It runs after step J. It copies whole files and takes checksums and line
# counts; it opens no table to read it, deletes nothing, and changes nothing under work/.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run019
DEST=/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019
export LC_ALL=C R DEST
echo "host=$(hostname) job=$SLURM_JOB_ID start=$(date -Is)"
test -d $R/work/score
test ! -e "$DEST"
cd $R/work
test -z "$(find . -type p -o -type l)"
find . -type d -name rehearsal -prune -o -path ./index -prune -o -type f -print | sed 's#^\./##' | sort > $R/hpc/run/copy.list.txt
if grep -q '^index/\|^rehearsal/\|/rehearsal/' $R/hpc/run/copy.list.txt; then echo "the list has a file that is not to be copied" >&2; exit 1; fi
need=$(tr '\n' '\0' < $R/hpc/run/copy.list.txt | du -cb --files0-from=- | tail -n 1 | cut -f1)
free=$(( $(df --output=avail -k "$(dirname $DEST)" | tail -n 1) * 1024 ))
echo "files: $(wc -l < $R/hpc/run/copy.list.txt); bytes to copy: $need; bytes free at the destination: $free"
if [ "$free" -lt $(( need * 2 )) ]; then echo "less than twice the space is free: nothing was copied" >&2; exit 1; fi
mkdir "$DEST"
one() {  # one file: checksum of the source, copy, checksum of the copy, one line of the manifest
    local f=$1 lines sha bytes copy_sha copy_bytes same
    case "$f" in *.bam) lines=. ;; *) lines=$(wc -l < "$f") ;; esac
    sha=$(sha256sum "$f" | cut -d ' ' -f 1); bytes=$(stat -c %s "$f")
    mkdir -p "$DEST/$(dirname "$f")"
    cp --no-clobber "$f" "$DEST/$f"
    copy_sha=$(sha256sum "$DEST/$f" | cut -d ' ' -f 1); copy_bytes=$(stat -c %s "$DEST/$f")
    if [ "$sha" = "$copy_sha" ] && [ "$bytes" = "$copy_bytes" ]; then same=yes; else same=no; fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$f" "$bytes" "$lines" "$sha" "$DEST/$f" "$copy_bytes" "$copy_sha" "$same"
}
export -f one
mkdir -p $R/hpc/run/copy.parts
xargs -a $R/hpc/run/copy.list.txt -d '\n' -P 8 -I{} bash -c 'one "$1" > $R/hpc/run/copy.parts/$(echo "$1" | tr / _).tsv' _ {}
{ printf 'path_under_work\tbytes\tlines\tsha256\tcopy\tcopy_bytes\tcopy_sha256\tcopy_is_the_source\n'
  while read -r f; do cat "$R/hpc/run/copy.parts/$(echo "$f" | tr / _).tsv"; done < $R/hpc/run/copy.list.txt; } > $R/hpc/run/copy.manifest.tsv
test "$(tail -n +2 $R/hpc/run/copy.manifest.tsv | wc -l)" -eq "$(wc -l < $R/hpc/run/copy.list.txt)"
test "$(find "$DEST" -type f | wc -l)" -eq "$(wc -l < $R/hpc/run/copy.list.txt)"
if tail -n +2 $R/hpc/run/copy.manifest.tsv | awk -F '\t' '$8 != "yes"' | grep -q .; then echo "a copy is not its source" >&2; exit 1; fi
du -sb "$DEST"
echo "DONE $(date -Is)"
