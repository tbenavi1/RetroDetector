#!/usr/bin/env python3
"""Run specification 020: write the job script from the shell blocks of the specification.

Written by the HPC agent. Every command of a step is the text of the specification, byte for byte:
this script copies the blocks out of the markdown file of the checkout and puts around them the
lines that a Slurm job needs (the names that the specification leaves to the cluster, the PATH, and
the work directory). It reads the markdown file and nothing else, and runs no step.

    python3 make_job_script.py CHECKOUT OUT_FILE
"""
import re
import sys
from pathlib import Path

checkout, out = Path(sys.argv[1]), Path(sys.argv[2])
SPEC = checkout / "docs/dev/run-specs/020-the-mapped-reads-of-line-335-at-the-junction-of-t09.md"
R = "/scratch/rranallo-benavidez/retrodetector-work/run020"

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
assert sorted(found) == ["A", "B", "C", "D", "E", "start"], sorted(found)

text = f"""#!/bin/bash
#SBATCH --job-name=rd020
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --chdir={R}/work
#SBATCH --output={R}/hpc/slurm/%x-%j.out
#SBATCH --error={R}/hpc/slurm/%x-%j.err
# Run specification 020, the mapped reads of line 335 at the junction of T09: steps A to E, in one job, once.
#
# Written by the HPC agent with make_job_script.py. Between the lines "# ---- specification" and
# "# ---- end" stands the text of the specification, byte for byte. The lines around it give the
# names that the specification leaves to the cluster, and change no option of samtools or of the
# script of the repository. The tools are the two environments that run 019 used, as they are.
set -euo pipefail
R={R}
C=$R/RetroDetector
RUN_COMMIT=58da2bb9fc9361034bc12d4e85f3a9e4039329e5   # typed from the message that starts the run
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
R19=/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019
TOOLS=/scratch/rranallo-benavidez/retrodetector-work/run019
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$TOOLS/env/bin:$TOOLS/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
cd $R/work
echo "slurm=$SLURM_JOB_ID host=$(hostname) cores=$SLURM_CPUS_PER_TASK start=$(date -Is)"
"""
for name in ("start", "A", "B", "C", "D", "E"):
    label = "the start block" if name == "start" else f"step {name}"
    text += f"# ---- specification, {label}\n{found[name]}# ---- end\n"
    if name == "start":
        text += "which samtools python git\nPS4='+ [$(date +%T)] '\nset -x\n"
text += """set +x
echo "lines of git status of the checkout, with ignored files: $(git -C $C status --porcelain --ignored | wc -l)"
echo "DONE $(date -Is)"
"""
assert not out.exists(), out
out.write_text(text)
print(out, len(text.splitlines()), "lines")
