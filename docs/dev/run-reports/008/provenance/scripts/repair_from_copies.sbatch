#!/bin/bash
#SBATCH --job-name=rd008_repair
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run008/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run008/hpc/slurm/%x-%j.err
# Run specification 008: SRR835228_2.fastq.gz put together from the two copies that were fetched.
# NOT a step of the specification. It is submitted only if Rhyker decides so.
#
# Both copies have the bytes of the archive's table and another MD5. compare_bytes.py found that
# they differ in five stretches of 201 bytes and nowhere else. In each stretch one of the two
# copies holds an error message of the archive's own server in place of the bytes of the file
# ("<Error><Code>ConnectionClosedException</Code>..."), and the other does not.
#
# This job takes the copy in fastq/ and, in each stretch where that copy holds the message and
# the other copy does not, writes the bytes of the other copy. It stops and changes nothing if a
# stretch is not so. Every byte of the result was fetched from the location of the archive's
# table. It fetches nothing, decompresses nothing, and reads no read. Whether the result is the
# archive's file is decided by the archive command of the specification alone (its MD5), which
# refetch_verify.sbatch runs after this job.
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run008/hpc/scripts/common.sh
run=SRR835228
name=SRR835228_2.fastq.gz
first=set-aside/$name.checksum_differs          # the copy of the correction
second=set-aside/$name.checksum_differs.second  # the copy of the ranges, moved there by this job
mkdir logs/repair
state=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["status"])' status/$run.json)
if [ "$state" != checksum_differs ] || [ ! -e fastq/$name ] || [ ! -e $first ] || [ -e $second ] || [ -e fastq/$name.part ]; then
    echo "the state is not the one that this job is for" >&2
    exit 1
fi
# the stretches must be those of the two copies as they are now
python $R/hpc/scripts/compare_bytes.py fastq/$name $first logs/repair/$name.stretches.before.tsv 2> logs/repair/$name.compare.before.txt
cat logs/repair/$name.compare.before.txt
cp -p status/$run.json set-aside/$run.status.checksum_differs.second.json
mv -n fastq/$name $second
cp $second fastq/$name.part
python - $second $first fastq/$name.part logs/repair/$name.stretches.before.tsv logs/repair/$name.patched.tsv <<'PY'
import sys
second, first, part, stretches, out = sys.argv[1:6]
MESSAGE = b"<Error><Code>ConnectionClosedException</Code>"
todo, lines = [], []
for line in open(stretches):
    if line.startswith(("#", "first")):
        continue
    a, b = (int(x) for x in line.split("\t")[:2])
    found = {}
    for label, path in (("second", second), ("first", first)):
        with open(path, "rb") as handle:
            # the message can begin before the first byte that differs: read 300 bytes before it too
            handle.seek(max(a - 1 - 300, 0))
            around = handle.read(b - a + 1 + 600)
            handle.seek(a - 1)
            found[label] = (MESSAGE in around, handle.read(b - a + 1))
    if found["second"][0] and not found["first"][0]:
        todo.append((a, found["first"][1]))
        lines.append((a, b, "the copy of the ranges", "the copy of the correction"))
    elif found["first"][0] and not found["second"][0]:
        lines.append((a, b, "the copy of the correction", "kept, the copy of the ranges"))
    else:
        sys.exit(f"stretch {a} to {b}: the message is in both copies or in neither. Nothing was written.")
with open(part, "r+b") as handle:
    for a, data in todo:
        handle.seek(a - 1)
        handle.write(data)
with open(out, "w") as handle:
    handle.write("first_byte\tlast_byte\tbytes\tthe_message_of_the_server_is_in\tbytes_of_the_result_are_from\n")
    for a, b, where, source in lines:
        handle.write(f"{a}\t{b}\t{b - a + 1}\t{where}\t{source}\n")
print(f"{len(todo)} stretches written, {sum(len(d) for _a, d in todo)} bytes", file=sys.stderr)
PY
cat logs/repair/$name.patched.tsv
if [ "$(stat -c %s fastq/$name.part)" != "$(stat -c %s $second)" ]; then
    echo "the result does not have the bytes of the copy" >&2
    exit 1
fi
mv fastq/$name.part fastq/$name
for other in $first $second; do
    python $R/hpc/scripts/compare_bytes.py fastq/$name $other logs/repair/$name.against.$(basename $other).tsv 2>> logs/repair/$name.compare.after.txt
done
cat logs/repair/$name.compare.after.txt
ls -l fastq/${run}* set-aside
set +x; date -Is; echo "REPAIR_DONE $run"
