#!/usr/bin/env python3
"""Run specification 019: write the job scripts from the shell blocks of the specification.

Written by the HPC agent. Every command of a step is the text of the specification, byte for byte:
this script copies the blocks out of the markdown file of the checkout and puts the lines that a
Slurm job needs around them (the names that the specification leaves to the cluster, the PATH, and
the work directory). It is run once, before the first job, and the scripts that it wrote are the
ones that are submitted and reported.

    python make_job_scripts.py CHECKOUT OUT_FOLDER
"""
import re
import sys
from pathlib import Path

checkout, out = Path(sys.argv[1]), Path(sys.argv[2])
SPEC = checkout / "docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md"
R = "/scratch/rranallo-benavidez/retrodetector-work/run019"


def blocks() -> dict[str, str]:
    found: dict[str, str] = {}
    step, inside = "start", False
    for line in SPEC.read_text().splitlines():
        heading = re.match(r"### ([A-Z])\. ", line)
        if heading:
            step = heading.group(1)
        elif line.startswith("```"):
            inside = line == "```sh"
        elif inside:
            found[step] = found.get(step, "") + line + "\n"
    return found


B = blocks()
assert sorted(B) == sorted(["start", *"ABCDEFGHIJ"]), sorted(B)


def head(name: str, cpus: int, mem: str, time: str, what: str) -> str:
    return f"""#!/bin/bash
#SBATCH --job-name=rd019_{name}
#SBATCH --cpus-per-task={cpus}
#SBATCH --mem={mem}
#SBATCH --time={time}
#SBATCH --chdir={R}/work
#SBATCH --output={R}/work/slurm/%x-%j.out
#SBATCH --error={R}/work/slurm/%x-%j.err
# Run specification 019, the scored run on the lines of Tan et al. 2016: {what}
#
# Written by the HPC agent with make_job_scripts.py. Between the lines "# ---- specification" and
# "# ---- end" stands the text of the specification, byte for byte. The lines around it give the
# names that the specification leaves to the cluster, and change no option of bwa, samtools,
# retrodetector, or any script of the repository.
set -euo pipefail
R={R}
C=$R/RetroDetector
RUN_COMMIT=467e0c30d86348699a39f6e1f24b6660c0370e37   # typed from the message that starts the run
READS=/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/fastq
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
ISO1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=$SLURM_CPUS_PER_TASK
cd $R/work
"""


def spec(*steps: str) -> str:
    text = ""
    for step in steps:
        name = "the first block of every job" if step == "start" else f"step {step}"
        text += f"# ---- specification, {name}\n{B[step]}# ---- end\n"
    return text


RECORD = """mkdir -p provenance/jobs
echo "job=$JOB slurm=$SLURM_JOB_ID host=$(hostname) threads=$THREADS start=$(date -Is)" > provenance/jobs/$JOB.$SLURM_JOB_ID.txt
PS4='+ [$(date +%T)] '
set -x
"""
DONE = """set +x
echo "end=$(date -Is)" >> provenance/jobs/$JOB.$SLURM_JOB_ID.txt
echo "DONE $JOB $(date -Is)"
"""

setup = head("setup", 4, "16G", "12:00:00", "steps A and B.") + "JOB=setup\n" + spec("start") + RECORD + spec("A", "B") + DONE

line = head("line", 32, "128G", "4-00:00:00", "the rehearsal (steps C, D to H, and I) and a line (steps D to H).")
line += """# One script for the rehearsal and for each of the nine lines, so that the rehearsal runs the job
# script of a line. LINE is given at submission (sbatch --export=ALL,LINE=...).
LINE=${LINE:?}
case "$LINE" in
    rehearsal) JOB=rehearsal ;;
    303|306|335|380|399|427|437|714|859) JOB=line$LINE ;;
    *) echo "no line of this run: $LINE" >&2; exit 1 ;;
esac
"""
line += spec("start") + RECORD
line += """if [ "$LINE" = rehearsal ]; then
""" + spec("C") + """else
    # a line of the nine starts only when the check of the rehearsal has been written
    test -s rehearsal/check.json
fi
"""
line += spec("D", "E", "F", "G", "H")
line += """if [ "$LINE" = rehearsal ]; then
""" + spec("I") + """fi
""" + DONE

score = head("score", 8, "128G", "2-00:00:00", "step J, once, after all nine lines.") + "JOB=score\n" + spec("start") + RECORD + spec("J") + DONE

for name, text in (("setup.sbatch", setup), ("line.sbatch", line), ("score.sbatch", score)):
    path = out / name
    assert not path.exists(), path
    path.write_text(text)
    print(path, len(text.splitlines()), "lines")
