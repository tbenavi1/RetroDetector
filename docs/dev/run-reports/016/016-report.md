# Run report 016: the molecules that a flank takes away

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 12 December 2026
Specification: `docs/dev/run-specs/016-the-molecules-that-a-flank-takes-away.md`

**All of it ran: step A (part L, the long reads) and step B (part S, the pairs of ISO1 on the rows of run 013).** The inputs were verified first, and no step stopped. `lost_adds_up.py` ran twice and stopped in neither. **[ran]**

**This run measures no accuracy, changes no call, and chooses nothing.** It aligned nothing and read the records that run 015 wrote. Nobody knows where these reads came from. **[read]** (the specification)

**A break names no other boundary.** A gap of some length beside a junction does not show that a copy has another junction there, and this report proposes none. A break that recurs at an intron has more than one possible cause: the sequence of what the reads came from, a systematic error of the reads, a repeat, and where the aligner places a gap. The run tells none of them from another. **[read]** (the specification)

**No gene was looked up, and no read of Tan et al. was touched** (section 3). **[ran]**

**Each pair of rules is counted apart, and each sample apart.** The three pairs are never added: the same molecule can be lost in more than one of them. The two samples are two technologies and are not compared with each other. **[read]** (the specification)

Commit: `e4ded5947426d4551ff9ef831e07b1db40c071ca` on `dev`, the merge of pull request 61, in a new clone. It contains the specification, `docs/dev/run-specs/016/lost_adds_up.py`, and `docs/dev/benchmarks/aligned_at_junction.py` with `--lost` as merged, and run report 015. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

The words of the tables, as the script of the checkout defines them. A molecule is **lost** in a pair of rules when it counts under the first and not under the second. A **break** is a side of the junction where the stretch without a gap is shorter than K, with what ends it (`I`, `D`, or `N`), its length in full, and the run, which is the aligned bases before it. Read bases inserted between the two bases that meet at the junction are a break on the side `junction` with a run of 0. `left` and `right` are on the transcript. The **top break** of an intron is the one that the most lost molecules have, and its **share** is `with_top` over `lost`. **[read]** (`docs/dev/benchmarks/aligned_at_junction.py`)

## 1. Anything surprising, and the results in short

**Nothing stopped, and every number that the specification says is known beforehand holds,** in steps A and B. `lost_adds_up.py` ran twice and printed 83 lines: 10 begin with `holds`, 18 with `counted`, and 55 with `example`. It printed nothing on standard error. The nine tables of run 015 came out byte for byte in both steps, and no records table was made again. **[ran]**

**What the lost molecules have beside the junction is what the specification says is not known beforehand.** It is this, each pair of rules apart and each sample apart. A break names no other boundary, and a break that recurs at an intron has more than one possible cause, of which this run tells none from another. **[read]** (the specification)

**The introns that lose the call, by the share of their lost molecules that have the top break** (`with_top` over `lost`; `long/aligned.lost.tsv` and `short/aligned.run013.lost.tsv`). An intron once, the three pairs of rules never added, and the cut-offs a way to count that defines no kind of intron: **[ran]**

| Sample | Pair of rules | Introns that lose the call | Top break on 90% or more of the lost | Of them tied | On 50% to under 90% | Of them tied | On under 50% | Of them tied | Molecules lost at them |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| the long reads | `gapless_1` to `gapless_5` | 100 | 84 | 0 | 11 | 1 | 5 | 0 | 11,162 |
| the long reads | `aligned_5_and_boundary_aligned` to `gapless_5` | 101 | 86 | 1 | 8 | 1 | 7 | 2 | 11,281 |
| the long reads | `gapless_1` to `gapless_3` | 78 | 65 | 0 | 8 | 0 | 5 | 0 | 8,002 |
| the pairs of ISO1, rows of run 013 | `gapless_1` to `gapless_5` | 11 | 8 | 0 | 2 | 0 | 1 | 0 | 9,225 |
| the pairs of ISO1, rows of run 013 | `aligned_5_and_boundary_aligned` to `gapless_5` | 11 | 9 | 0 | 2 | 0 | 0 | 0 | 8,983 |
| the pairs of ISO1, rows of run 013 | `gapless_1` to `gapless_3` | 5 | 4 | 0 | 1 | 0 | 0 | 0 | 469 |

- **On the long reads, `gapless_1` to `gapless_5`:** of the 84 introns that lose the call with the top break on 90% or more of the lost molecules and no tie, the top break is a deletion at 30 and an insertion at 54. It lies on the left at 56, on the right at 28, and comes after a run of 1 at 25, of 2 at 37, of 3 at 17, of 4 at 5. At 73 of the 84 it has a length of 1 to 3, and the longest is 172. **[ran]**
- **On the long reads, `aligned_5_and_boundary_aligned` to `gapless_5`:** of the 85 introns that lose the call with the top break on 90% or more of the lost molecules and no tie, the top break is a deletion at 24 and an insertion at 61. It lies on the left at 53, on the right at 25, between the two bases at the junction at 7, and comes after a run of 0 at 7, of 1 at 23, of 2 at 36, of 3 at 14, of 4 at 5. At 77 of the 85 it has a length of 1 to 3, and the longest is 8. **[ran]**
- **On the pairs of ISO1, rows of run 013, `gapless_1` to `gapless_5`:** of the 8 introns that lose the call with the top break on 90% or more of the lost molecules and no tie, the top break is a deletion at 4 and an insertion at 4. It lies on the left at 7, on the right at 1, and comes after a run of 1 at 4, of 2 at 2, of 3 at 1, of 4 at 1. At 4 of the 8 it has a length of 1 to 3, and the longest is 21. **[ran]**
- **On the pairs of ISO1, rows of run 013, `aligned_5_and_boundary_aligned` to `gapless_5`:** of the 9 introns that lose the call with the top break on 90% or more of the lost molecules and no tie, the top break is a deletion at 1 and an insertion at 8. It lies on the left at 4, between the two bases at the junction at 5, and comes after a run of 0 at 5, of 1 at 3, of 2 at 1. At 7 of the 9 it has a length of 1 to 3, and the longest is 9. **[ran]**

**On the long reads, many of the introns that lose the call are alike, and each is counted once.** From `gapless_1` to `gapless_5`, 21 of the 84 introns with 90% or more and no tie have one top break, an insertion of 3 on the left, after a run of 2. They are introns of 21 genes, all on `NC_004354.4` between 22,143,418 and 22,252,014. 21 introns of the 100 that lose the call have a line that is the same as that of another in every column but the gene and the position, in 3 groups of 14, 5, and 2 (section 7). It is so from the nominated condition too. On the pairs no two introns that lose the call have such a line. **[ran]**

The tables of this run have no name of a molecule, so they cannot say whether introns that are alike have the same molecules. If they do, the tallies by intron count one thing several times. **[inferred]**

A later run could count the distinct lost molecules over the introns of each such group, from the rows of run 009 and the records of run 015, before a number of introns of this report is read as a number of separate cases. **[proposed]**

**On the pairs, most of the molecules that a flank of five takes are at one intron,** as run 015 found: `Dmel_CR45851` loses 7,340 of the 9,477 that are lost from `gapless_1` to `gapless_5`. 7,267 of them (99.0%) have its top break, an insertion of 3 on the left, after a run of 1, and 7,189 have it alone. **[ran]**


## 2. Code, tools, and environment

- Commit `e4ded5947426d4551ff9ef831e07b1db40c071ca` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run016/RetroDetector`, checked out at that commit, which was the head of `dev`. `git log` of the clone has the merges of pull requests 60 (`e1867c1`) and 61 (`e4ded59`). **[ran]**
- The checkout was clean before and after: `git status --porcelain` printed nothing in the setup job and after each of the three jobs, and no ignored file was in it either (`provenance/environment/versions.txt`, and the `*.checkout-status.*` and `*.checkout-ignored.*` files of `provenance/run-logs/`, which are empty). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16. samtools is not needed and was not installed. The package `retrodetector` is not installed: the scripts read it from the checkout. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job. The commands of the specification ran as `python`, without `-I`, so the second setting held and nothing was written into the checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit of C: e4ded5947426d4551ff9ef831e07b1db40c071ca
status of C: []
ignored files of C: []
python: Python 3.12.16
retrodetector installed: no
git: git version 2.47.3
time: time (GNU Time) 1.9
coreutils: sha256sum (GNU coreutils) 8.32
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 3. No gene was looked up, and no read of Tan et al. was touched

- **[ran]** **No gene was looked up.** I searched for no gene anywhere: not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web. Nothing was compared with the panel of Bai et al., and I did not open `docs/dev/truth-sets/bai-panel-curation/`. A gene in this report is the name that a table of this run gives it.
- **[ran]** **No boundary is named.** A break is given as the table gives it: its side, what ends the run, its length, and the run. This report says of no intron that its annotation is wrong or that its copy differs, and names no form of an intron as the copied one.
- **[ran]** **No read of Tan et al. was touched.** No job and no command of mine in this run read a file of run 008 or anything under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The paths that the jobs read are those of section 5 and the checkout, and the job scripts name no other.
- **[ran]** **Nothing was aligned, and no records table was made again.** The two steps read the two records tables that run 015 left on scratch, after their checksums were verified.
- **[ran]** **No setting was chosen from a table of this run.** The pairs of rules and the K are those of the specification, and every command ran once.
- **[ran]** **No read name is in this report or its folder.** The script that put the folder together checks that no table has a column of read names and that no read name of the two records tables is anywhere in the folder (section 6, point 6).

## 4. Commands, Slurm scripts, and jobs

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). One core for each job, as the specification says is enough: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41743527 | `rd016_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 1 | 8G | 2026-12-12T14:06:47 | 00:01:50 | COMPLETED, 0:0 | 2216352K | `g-c-1-6-27` |
| 41743528 | `rd016_checks` | `provenance/scripts/checks.sbatch`: the inputs are verified | 1 | 8G | 2026-12-12T14:09:10 | 00:00:03 | COMPLETED, 0:0 | 260948K | `g-h-1-8-25` |
| 41743529 | `rd016_step_A` | `provenance/scripts/step_A.sbatch`: step A, part L | 1 | 16G | 2026-12-12T14:09:40 | 00:00:25 | COMPLETED, 0:0 | 2059708K | `g-c-1-6-27` |
| 41743530 | `rd016_step_B` | `provenance/scripts/step_B.sbatch`: step B, part S | 1 | 16G | 2026-12-12T14:09:40 | 00:00:08 | COMPLETED, 0:0 | 434504K | `g-c-1-6-28` |


`MaxRSS` of `sacct` is that of the whole batch step, and holds the file cache of the job where a job takes checksums of large files. The memory of a command is the number of `/usr/bin/time` in section 9. **[inferred]**

The job ids (`provenance/jobids.txt`): **[ran]**

```
setup=41743527
checks=41743528 (the inputs are verified)
step_A=41743529
step_B=41743530
```


How the jobs were submitted, from the login node. Steps A and B waited for the job of the checks: **[ran]**

```sh
S0=$(sbatch --parsable hpc/scripts/setup.sbatch)
K0=$(sbatch --parsable --dependency=afterok:$S0 --kill-on-invalid-dep=yes hpc/scripts/checks.sbatch)
SA=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/step_A.sbatch)
SB=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/step_B.sbatch)
```

Every job script reads `provenance/scripts/common.sh` first, which sets `C`, the names of the inputs, and the `PATH`, and goes to the run directory `/scratch/rranallo-benavidez/retrodetector-work/run016/work`, which was new. Then come the lines with which the specification says every job script starts: **[ran]**

```sh
# Run specification 016: settings and helpers shared by the job scripts. Sourced before the lines that the
# specification asks for, since those lines need C. Written by the HPC agent. Nothing here changes an option of
# a script of the checkout.
R=/scratch/rranallo-benavidez/retrodetector-work/run016
C=$R/RetroDetector
W15=/scratch/rranallo-benavidez/retrodetector-work/run015/work
ROWS=/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv
ROWS13=/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
JOB=${SLURM_JOB_ID:-none}
echo "host=$(hostname) job=$JOB threads=$THREADS start=$(date -Is)" >&2
mkdir -p $R/work/logs
cd $R/work

said() {  # status, standard output, standard error of a python command: print both, and end the job if it failed
    local code=$1 out=$2 err=$3
    if [ -n "$out" ]; then cat $out; fi
    cat $err >&2
    if [ $code -ne 0 ]; then
        echo "the command ended with status $code; its standard error is $err" >&2
        exit $code
    fi
}

sizes() {  # path, bytes, lines, and SHA-256 of every file that this job wrote with the given names
    local f
    for f in $(ls "$@" | LC_ALL=C sort); do
        printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
    done
}

begin() {  # the tools, and the trace of the shell from here on
    which python; python --version
    echo "threads $THREADS" > logs/$1.threads.$JOB.txt
    PS4='+ [$(date +%T)] '
    set -x
}

finish() {  # the state of the checkout after the job
    set +x
    (cd $C && git status --porcelain) > logs/$1.checkout-status.$JOB.txt
    (cd $C && git status --porcelain --ignored | grep '^!!' || true) > logs/$1.checkout-ignored.$JOB.txt
    date -Is; echo "DONE $1"
}
```


`provenance/scripts/checks.sbatch`, whole. The lines of the specification are between the two marks: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd016_checks
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.err
# Run specification 016: the inputs are verified before anything else. This job reads the inputs and
# writes logs/. It runs no step and makes no table. A report that does not hold, or a file of part L
# that is gone or differs, ends the job, and no other job starts. A file of part S that is gone or
# differs is written into logs/part_S.inputs.txt, the job goes on, step B is left out, and step A runs.
source /scratch/rranallo-benavidez/retrodetector-work/run016/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/016
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
DRAW=$C/docs/dev/run-specs/014/draw.tsv
PART_S=$C/docs/dev/run-specs/015/introns_of_part_s.tsv
K="1 3 4 5 6 8 10"
PAIRS="gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
# ---- end of the lines of the specification
begin checks
REP=$C/docs/dev/run-reports
L_SUM=d1d3973e332725a00687663a02f9799ba6d85d533f0ac1ff485e60f21289e5d6   # long/records.tsv, as the specification gives it
S_SUM=acb0e767db54d69a2a4799e50a2cb0d23e07dbaf7967266a6db2e854b87df41e   # short/records.tsv
R13_SUM=0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b # ROWS13

expect() {  # manifest (path bytes lines sha256), path: the SHA-256 line for sha256sum -c
    awk -F '\t' -v path="$2" '$1 == path {print $4 "  " path}' $1
}
lines_of() {  # manifest (path bytes lines sha256), path: the line count that the manifest gives
    awk -F '\t' -v path="$2" '$1 == path {print $3}' $1
}

# the reports of runs 009, 013, and 015 in the checkout, each against its own files.sha256
: > logs/check.reports.txt
for n in 009 013 015; do
    (cd $REP/$n && sha256sum -c files.sha256) > logs/check.report$n.txt
    listed=$(wc -l < $REP/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    if [ "$listed" -ne "$held" ]; then
        echo "the files of report $n are not those of its files.sha256" >&2
        exit 1
    fi
done
# the checkout: its commit, the number of changed files, and the scripts and lists that the steps read
{ (cd $C && git rev-parse HEAD && git status --porcelain | wc -l)
  sha256sum $B/aligned_at_junction.py $S/lost_adds_up.py $DRAW $PART_S
  wc -l $DRAW $PART_S; } | tee logs/check.checkout.txt

# part L: the records table of run 015 and the rows of run 009
{ expect $REP/015/left-on-cluster.tsv $W15/long/records.tsv
  expect $REP/009/left-on-cluster.tsv $ROWS; } > logs/inputs_L.expected.sha256
cat logs/inputs_L.expected.sha256
if [ "$(wc -l < logs/inputs_L.expected.sha256)" -ne 2 ]; then
    echo "not both files of part L have a line in a manifest" >&2
    exit 1
fi
if [ "$(head -n 1 logs/inputs_L.expected.sha256 | cut -d ' ' -f 1)" != $L_SUM ]; then
    echo "left-on-cluster.tsv of run report 015 does not give the checksum of the specification for long/records.tsv" >&2
    exit 1
fi
sha256sum -c logs/inputs_L.expected.sha256 | tee logs/check.inputs_L.txt
if [ "$(grep -c ': OK$' logs/check.inputs_L.txt)" -ne 2 ] || [ "$(wc -l < logs/check.inputs_L.txt)" -ne 2 ]; then
    echo "not both files of part L were checked" >&2
    exit 1
fi
# the line counts: of the file, of the manifest, and of the specification
{ printf '%s\t%s\t%s\t%s\n' $W15/long/records.tsv "$(wc -l < $W15/long/records.tsv)" "$(lines_of $REP/015/left-on-cluster.tsv $W15/long/records.tsv)" 673273
  printf '%s\t%s\t%s\t%s\n' $ROWS "$(wc -l < $ROWS)" "$(lines_of $REP/009/left-on-cluster.tsv $ROWS)" 673273; } | tee logs/check.lines_L.tsv
if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_L.tsv | wc -l)" -ne 0 ]; then
    echo "a file of part L does not have the lines of its manifest and of the specification" >&2
    exit 1
fi
ls -l $W15/long/records.tsv $ROWS > logs/inputs_L.ls.txt

# part S: the records table of run 015 and the rows of run 013. A failure is written down and does
# not end the job.
check_S() {
    local f
    for f in $W15/short/records.tsv $ROWS13; do
        if [ ! -f $f ]; then echo "a file of part S is gone: $f"; return 1; fi
    done
    { expect $REP/015/left-on-cluster.tsv $W15/short/records.tsv
      expect $REP/013/left-on-cluster.tsv $ROWS13; } > logs/inputs_S.expected.sha256
    cat logs/inputs_S.expected.sha256
    if [ "$(wc -l < logs/inputs_S.expected.sha256)" -ne 2 ]; then echo "not both files of part S have a line in a manifest"; return 1; fi
    if [ "$(cut -d ' ' -f 1 logs/inputs_S.expected.sha256 | tr '\n' ' ')" != "$S_SUM $R13_SUM " ]; then
        echo "the reports of runs 015 and 013 do not give the checksums of the specification for the two files of part S"; return 1
    fi
    sha256sum -c logs/inputs_S.expected.sha256 > logs/check.inputs_S.txt || true
    cat logs/check.inputs_S.txt
    if [ "$(grep -c ': OK$' logs/check.inputs_S.txt)" -ne 2 ] || [ "$(wc -l < logs/check.inputs_S.txt)" -ne 2 ]; then echo "a file of part S differs"; return 1; fi
    { printf '%s\t%s\t%s\t%s\n' $W15/short/records.tsv "$(wc -l < $W15/short/records.tsv)" "$(lines_of $REP/015/left-on-cluster.tsv $W15/short/records.tsv)" 100270
      printf '%s\t%s\t%s\t%s\n' $ROWS13 "$(wc -l < $ROWS13)" "$(lines_of $REP/013/left-on-cluster.tsv $ROWS13)" 100270; } > logs/check.lines_S.tsv
    cat logs/check.lines_S.tsv
    if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_S.tsv | wc -l)" -ne 0 ]; then echo "a file of part S does not have the lines of its manifest and of the specification"; return 1; fi
    ls -l $W15/short/records.tsv $ROWS13 > logs/inputs_S.ls.txt
    return 0
}
set +e
( set +x; set -e; check_S ) > logs/check.part_S.txt 2>&1
code=$?
set -e
cat logs/check.part_S.txt
if [ $code -eq 0 ]; then echo ok; else tail -n 1 logs/check.part_S.txt; fi | tee logs/part_S.inputs.txt
finish checks
```


`provenance/scripts/step_A.sbatch`, step A: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd016_step_A
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.err
# Run specification 016, step A: part L, the molecules that a flank takes away on the long reads.
# The commands are those of the specification. Added by the HPC agent, and nothing else: common.sh,
# /usr/bin/time -v around each python command, the standard output and standard error of each kept
# in logs/ and printed, and the sizes of the files that the step wrote.
source /scratch/rranallo-benavidez/retrodetector-work/run016/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/016
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
DRAW=$C/docs/dev/run-specs/014/draw.tsv
PART_S=$C/docs/dev/run-specs/015/introns_of_part_s.tsv
K="1 3 4 5 6 8 10"
PAIRS="gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
# ---- end of the lines of the specification
begin step_A

echo "===== step A starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/A.compare.time \
python $B/aligned_at_junction.py compare --records $W15/long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv \
    --gapless $K --gap-introns $DRAW --lost $PAIRS --out long/aligned > logs/A.compare.out.txt 2> logs/A.compare.txt || code=$?
said $code logs/A.compare.out.txt logs/A.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long/aligned.*; } | tee logs/sizes_and_lines.A.tsv
set -x
code=0
/usr/bin/time -v -o logs/A.adds_up.time \
python $S/lost_adds_up.py --now long/aligned --before $REP15/long/aligned --lost $PAIRS > logs/A.adds_up.out.txt 2> logs/A.adds_up.txt || code=$?
said $code logs/A.adds_up.out.txt logs/A.adds_up.txt
echo "step A: $SECONDS seconds" | tee logs/step_A.seconds.$JOB.txt
finish step_A
```


`provenance/scripts/step_B.sbatch`, step B: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd016_step_B
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run016/hpc/slurm/%x-%j.err
# Run specification 016, step B: part S, the same on the pairs of ISO1, rows of run 013. The commands
# are those of the specification. Added by the HPC agent, and nothing else: common.sh, the line that
# ends the job when the job of the checks did not find the two files of part S as their reports give
# them, /usr/bin/time -v around each python command, the standard output and standard error of each
# kept in logs/ and printed, and the sizes of the files that the step wrote.
source /scratch/rranallo-benavidez/retrodetector-work/run016/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/016
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
DRAW=$C/docs/dev/run-specs/014/draw.tsv
PART_S=$C/docs/dev/run-specs/015/introns_of_part_s.tsv
K="1 3 4 5 6 8 10"
PAIRS="gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
# ---- end of the lines of the specification
begin step_B
if [ "$(cat logs/part_S.inputs.txt 2> /dev/null)" != "ok" ]; then
    echo "step B is left out: $(cat logs/part_S.inputs.txt 2> /dev/null || echo 'the job of the checks wrote no result')" | tee logs/B.left_out.txt >&2
    exit 1
fi

echo "===== step B starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/B.compare.time \
python $B/aligned_at_junction.py compare --records $W15/short/records.tsv --rows $ROWS13 \
    --introns $REP13/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $REP13/genome/iso1/iso1.genome_support.tsv \
    --gapless $K --gap-introns $PART_S --lost $PAIRS --out short/aligned.run013 > logs/B.compare.out.txt 2> logs/B.compare.txt || code=$?
said $code logs/B.compare.out.txt logs/B.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/aligned.run013.*; } | tee logs/sizes_and_lines.B.tsv
set -x
code=0
/usr/bin/time -v -o logs/B.adds_up.time \
python $S/lost_adds_up.py --now short/aligned.run013 \
    --before $REP15/short/aligned.run013 --lost $PAIRS > logs/B.adds_up.out.txt 2> logs/B.adds_up.txt || code=$?
said $code logs/B.adds_up.out.txt logs/B.adds_up.txt
echo "step B: $SECONDS seconds" | tee logs/step_B.seconds.$JOB.txt
finish step_B
```


## 5. The inputs, verified first

All checks ran in a job of their own, before anything else. Steps A and B started only after it had ended without an error. A report that did not hold, or a file of part L that was gone or differed, would have ended that job, and nothing else would have run. A file of part S that was gone or differed would have been written down, step B would have ended at its first line, and step A would have run. **[ran]**

Each report against its own `files.sha256` (`provenance/run-logs/check.reports.txt`, and one file for each report beside it): **[ran]**

```
report 009: 121 files listed, 121 hold
report 013: 146 files listed, 146 hold
report 015: 180 files listed, 180 hold
```

The checkout: its commit, the number of changed files, and the checksums and line counts of the two scripts, the draw, and the list of introns of part S (`provenance/run-logs/check.checkout.txt`): **[ran]**

```
e4ded5947426d4551ff9ef831e07b1db40c071ca
0
865605d622147df027fca872d295a771be56e327321eb9a335f70a45fb9fec85  $C/docs/dev/benchmarks/aligned_at_junction.py
60c8895f541336d154ccdc39c14fedc76293c58641b3052cee4f55e835c5f64a  $C/docs/dev/run-specs/016/lost_adds_up.py
c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384  $C/docs/dev/run-specs/014/draw.tsv
b05208a7d684aaaa27c110b43c967bec50e0086b6c7f34aa93092e2c078cd785  $C/docs/dev/run-specs/015/introns_of_part_s.tsv
  16 $C/docs/dev/run-specs/014/draw.tsv
   5 $C/docs/dev/run-specs/015/introns_of_part_s.tsv
  21 total
```

**Part L,** the records table of run 015 and the rows of run 009, against the manifests that the specification names (`provenance/run-logs/check.inputs_L.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run015/work/long/records.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
```

Their lines, of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run015/work/long/records.tsv` | 673,273 | 673,273 | 673,273 |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | 673,273 | 673,273 | 673,273 |

**Part S,** the records table of run 015 and the rows of run 013, against the manifests that the specification names (`provenance/run-logs/check.inputs_S.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run015/work/short/records.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv: OK
```

Their lines, of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run015/work/short/records.tsv` | 100,270 | 100,270 | 100,270 |
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv` | 100,270 | 100,270 | 100,270 |

The result of the check of part S is `ok` (`provenance/run-logs/part_S.inputs.txt`). The checksums that the two manifests give for the two records tables and for `ROWS13` are those that the specification gives. **[ran]**


No input was missing, and none differs. The rows of run 009 on scratch are purged on or after Friday 15 January 2027, as the specification says. This run ran on 12 December 2026, before that. **[read]** (the specification, and the date of the jobs)

## 6. Deviations from the specification, and additions

1. **[ran]** **Four jobs.** The setup, the checks of the inputs, step A, and step B, each with one core. Steps A and B ran at the same time after the checks: they read different inputs and write files of different names.
2. **[ran]** **`/usr/bin/time -v` is around each `python` command.**
3. **[ran]** **The standard output and standard error of each `python` command are kept in files of `logs/` and printed.** The `|| code=$?` after a command is for that: the job prints the files and then ends with the status of the command if it is not 0. None was.
4. **[ran]** **The tables of run 015 that the steps write again stay on scratch and are not in the folder,** as the specification says. The check found each of the nine the same as that of run report 015, byte for byte, in both steps.
5. **[ran]** **In this document a table of the breaks of one line shows its 12 breaks with the most molecules,** where a line has more. For `Dmel_CR45851` all breaks are shown, as the specification asks. The tables are in the folder whole.
6. **[ran]** **Checks of the folder, as additions.** The script that puts the folder together refuses a BAM or SAM file and a records table. It refuses any table with a column `read_name`, any read name of the two records tables of run 015 anywhere in the folder, and any stretch of twenty or more letters of `A`, `C`, `G`, `T`, and `N`. It copies a table of breaks only if it is under 5,000,000 bytes, which is how I took "under 5 MB". It refuses a statement of this document without a label.
7. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The checkout, the environment, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run016/`, as in the runs before. Everything that a step wrote is under `work/`.
8. **[ran]** **What I read outside the directories of rule 5.** To write the job scripts and the scripts of this report I read my own scripts of run 015 (its `hpc/` folder, which is no work directory).
9. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.

## 7. Step A, part L: the molecules that a flank takes away, on the long reads

### What the commands printed

The comparison printed, on standard error (`provenance/run-logs/A.compare.txt`): **[ran]**

```
as_now: 0 of 673272 rows rejected, 0 of 62217 molecules at an intron lost, 351 of 351 introns still called
aligned_1: 235448 of 673272 rows rejected, 3594 of 62217 molecules at an intron lost, 330 of 351 introns still called
aligned_5: 387306 of 673272 rows rejected, 6972 of 62217 molecules at an intron lost, 317 of 351 introns still called
aligned_10: 496404 of 673272 rows rejected, 20578 of 62217 molecules at an intron lost, 253 of 351 introns still called
not_crossed: 265371 of 673272 rows rejected, 4404 of 62217 molecules at an intron lost, 329 of 351 introns still called
boundary_aligned: 298074 of 673272 rows rejected, 7885 of 62217 molecules at an intron lost, 317 of 351 introns still called
junction_held: 320600 of 673272 rows rejected, 9434 of 62217 molecules at an intron lost, 307 of 351 introns still called
aligned_1_and_not_crossed: 276268 of 673272 rows rejected, 5102 of 62217 molecules at an intron lost, 326 of 351 introns still called
aligned_5_and_not_crossed: 417516 of 673272 rows rejected, 7666 of 62217 molecules at an intron lost, 316 of 351 introns still called
aligned_5_and_boundary_aligned: 430070 of 673272 rows rejected, 10073 of 62217 molecules at an intron lost, 308 of 351 introns still called
aligned_5_and_junction_held: 452490 of 673272 rows rejected, 11584 of 62217 molecules at an intron lost, 299 of 351 introns still called
gapless_1: 320600 of 673272 rows rejected, 9434 of 62217 molecules at an intron lost, 307 of 351 introns still called
gapless_3: 396550 of 673272 rows rejected, 18938 of 62217 molecules at an intron lost, 229 of 351 introns still called
gapless_4: 468058 of 673272 rows rejected, 22362 of 62217 molecules at an intron lost, 214 of 351 introns still called
gapless_5: 540488 of 673272 rows rejected, 24425 of 62217 molecules at an intron lost, 207 of 351 introns still called
gapless_6: 549871 of 673272 rows rejected, 25614 of 62217 molecules at an intron lost, 200 of 351 introns still called
gapless_8: 573779 of 673272 rows rejected, 27741 of 62217 molecules at an intron lost, 185 of 351 introns still called
gapless_10: 579101 of 673272 rows rejected, 29406 of 62217 molecules at an intron lost, 177 of 351 introns still called
```

**Every line that `lost_adds_up.py` printed,** on standard output (`provenance/run-logs/A.adds_up.out.txt`): **[ran]**

```
holds: the 9 tables of $C/docs/dev/run-reports/015/long/aligned are those of long/aligned, byte for byte
holds: the table of lost molecules has the 3 pairs of rules of the run
holds: for each pair, no intron has more molecules under the second rule, and the lines are the introns called under the first, each once
holds: on each of the 922 lines the support, the loss, and the calls add up
holds: the 2051 lines of breaks are those of the 725 lines with lost molecules, and no run ends at a clip
counted: gapless_1:gapless_3: 307 introns, 78 lose the call, 9301 molecules lost, 8002 at introns that lose the call and 1299 at introns that keep it
counted: gapless_1:gapless_3, the 78 introns that lose the call: 65 90_or_more, 8 50_to_90, 5 under_50, 0 no_loss
counted: gapless_1:gapless_3, the 229 introns that keep the call: 68 90_or_more (1 tied), 52 50_to_90 (15 tied), 6 under_50 (5 tied), 103 no_loss
counted: gapless_1:gapless_5: 307 introns, 100 lose the call, 14695 molecules lost, 11162 at introns that lose the call and 3533 at introns that keep it
counted: gapless_1:gapless_5, the 100 introns that lose the call: 84 90_or_more, 11 50_to_90 (1 tied), 5 under_50, 0 no_loss
counted: gapless_1:gapless_5, the 207 introns that keep the call: 68 90_or_more (1 tied), 68 50_to_90 (19 tied), 22 under_50 (11 tied), 49 no_loss
counted: aligned_5_and_boundary_aligned:gapless_5: 308 introns, 101 lose the call, 14028 molecules lost, 11281 at introns that lose the call and 2747 at introns that keep it
counted: aligned_5_and_boundary_aligned:gapless_5, the 101 introns that lose the call: 86 90_or_more (1 tied), 8 50_to_90 (1 tied), 7 under_50 (2 tied), 0 no_loss
counted: aligned_5_and_boundary_aligned:gapless_5, the 207 introns that keep the call: 64 90_or_more (2 tied), 73 50_to_90 (21 tied), 25 under_50 (10 tied), 45 no_loss
example: gapless_1:gapless_3, most molecules lost: CG4118 NT_037436.4 16577313 16577382: 450 of 458 lost, 449 with the top break (0.9978), which is right I 1 1, tied 1
example: gapless_1:gapless_3, most molecules lost: CG1651 NC_004353.4 115203 115257: 337 of 337 lost, 208 with the top break (0.6172), which is left I 4 1, tied 1
example: gapless_1:gapless_3, most molecules lost: CG1455 NT_033777.3 31043471 31043717: 233 of 235 lost, 231 with the top break (0.9914), which is left D 3 1, tied 1
example: gapless_1:gapless_3, most molecules lost: CG8331 NT_033778.4 14170723 14172289: 221 of 229 lost, 221 with the top break (1.0000), which is right I 1 2, tied 1
example: gapless_1:gapless_3, most molecules lost: CG13325 NT_033778.4 13124929 13124986: 220 of 224 lost, 217 with the top break (0.9864), which is right D 1 2, tied 1
example: gapless_1:gapless_3, lowest share: CG18000 NC_004354.4 20229073 20229139: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_3, lowest share: CG32823 NC_004354.4 20190416 20190482: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_3, lowest share: CG33497 NC_004354.4 20182692 20182758: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_3, lowest share: CG46275 NC_004354.4 20198132 20198198: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_3, lowest share: CG46276 NC_004354.4 20205856 20205922: 30 of 32 lost, 14 with the top break (0.4667), which is left I 2 2, tied 1
example: gapless_1:gapless_5, most molecules lost: CG32708 NC_004354.4 9086319 9086396: 823 of 824 lost, 661 with the top break (0.8032), which is left I 4 3, tied 1
example: gapless_1:gapless_5, most molecules lost: CG4118 NT_037436.4 16577313 16577382: 451 of 458 lost, 449 with the top break (0.9956), which is right I 1 1, tied 1
example: gapless_1:gapless_5, most molecules lost: CG1651 NC_004353.4 115203 115257: 337 of 337 lost, 215 with the top break (0.6380), which is right I 5 3, tied 1
example: gapless_1:gapless_5, most molecules lost: CG1455 NT_033777.3 31043471 31043717: 233 of 235 lost, 232 with the top break (0.9957), which is right D 4 3, tied 1
example: gapless_1:gapless_5, most molecules lost: CG2999 NC_004353.4 906998 907073: 221 of 222 lost, 114 with the top break (0.5158), which is right I 8 4, tied 1
example: gapless_1:gapless_5, lowest share: CG18000 NC_004354.4 20229073 20229139: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: gapless_1:gapless_5, lowest share: CG32823 NC_004354.4 20190416 20190482: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: gapless_1:gapless_5, lowest share: CG33497 NC_004354.4 20182692 20182758: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: gapless_1:gapless_5, lowest share: CG46275 NC_004354.4 20198132 20198198: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: gapless_1:gapless_5, lowest share: CG46276 NC_004354.4 20205856 20205922: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG32708 NC_004354.4 9086319 9086396: 823 of 824 lost, 661 with the top break (0.8032), which is left I 4 3, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG4118 NT_037436.4 16577313 16577382: 451 of 458 lost, 449 with the top break (0.9956), which is right I 1 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG1651 NC_004353.4 115203 115257: 224 of 224 lost, 215 with the top break (0.9598), which is right I 5 3, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG8331 NT_033778.4 14170723 14172289: 222 of 230 lost, 221 with the top break (0.9955), which is right I 1 2, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: CG2999 NC_004353.4 906998 907073: 221 of 222 lost, 114 with the top break (0.5158), which is right I 8 4, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG32602 NC_004354.4 14283932 14284004: 10 of 10 lost, 4 with the top break (0.4000), which is left D 3 4, tied 2
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG9463 NT_033779.5 8766597 8766659: 10 of 10 lost, 4 with the top break (0.4000), which is left D 2 2, tied 3
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG18000 NC_004354.4 20229073 20229139: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG32823 NC_004354.4 20190416 20190482: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: CG33497 NC_004354.4 20182692 20182758: 31 of 32 lost, 14 with the top break (0.4516), which is left I 2 2, tied 1
```

and on standard error (`provenance/run-logs/A.adds_up.txt`, which is empty): **[ran]**


**The nine lines that begin with `counted:` are above. Their first line for each pair of rules, beside the table of the specification** (the counts of this run are made here again from `long/aligned.lost.tsv`): **[ran]**

| Pair of rules |  | Introns called under the first | Lose the call | Molecules lost | At introns that lose the call | At introns that keep it | Keep the call and lose no molecule |  |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `gapless_1` to `gapless_3` | the specification | 307 | 78 | 9,301 | 8,002 | 1,299 | 103 |  |
|  | this run | 307 | 78 | 9,301 | 8,002 | 1,299 | 103 | holds |
| `gapless_1` to `gapless_5` | the specification | 307 | 100 | 14,695 | 11,162 | 3,533 | 49 |  |
|  | this run | 307 | 100 | 14,695 | 11,162 | 3,533 | 49 | holds |
| `aligned_5_and_boundary_aligned` to `gapless_5` | the specification | 308 | 101 | 14,028 | 11,281 | 2,747 | 45 |  |
|  | this run | 308 | 101 | 14,028 | 11,281 | 2,747 | 45 | holds |

The introns that lose the call at a flank of five under one or the other rule to start from are 109, and 92 of them under both. The introns that either rule calls are 316. The specification says 109, 92, and 316: holds. **[ran]**


### The introns that lose the call at a flank of five

The main comparison, each pair of rules apart. Every one of these introns is a line of `long/aligned.lost.tsv`, which is in the folder. **[read]** (the specification)

#### From `junction_held`: `gapless_1` to `gapless_5`

**100 introns of the 307 that `gapless_1` calls lose the call under `gapless_5`,** with 11,162 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 84 with the top break on 90% or more of the lost molecules; 11 with the top break on 50% to under 90% of the lost molecules (1 of them tied); 5 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 84 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `left` | 56 | `I` | 54 | 1 | 30 | 1 | 25 |
| `right` | 28 | `D` | 30 | 2 | 9 | 2 | 37 |
|  |  |  |  | 3 | 34 | 3 | 17 |
|  |  |  |  | 4 | 2 | 4 | 5 |
|  |  |  |  | 5 | 4 |  |  |
|  |  |  |  | 6 | 1 |  |  |
|  |  |  |  | 8 | 1 |  |  |
|  |  |  |  | 21 | 1 |  |  |
|  |  |  |  | 42 | 1 |  |  |
|  |  |  |  | 172 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 3 on the left, after a run of 2, at 21 introns; an insertion of 1 on the right, after a run of 2, at 5 introns; a deletion of 1 on the left, after a run of 1, at 4 introns; a deletion of 1 on the left, after a run of 2, at 4 introns; an insertion of 1 on the left, after a run of 1, at 4 introns. **[ran]**

**Introns with one and the same line, `gapless_1` to `gapless_5`.** 21 introns that lose the call have a line that is the same as that of another in every column but the gene and the position, in 3 groups. An intron is counted once in every tally of this report. The tables have no name of a molecule, so they do not say whether the introns of a group have the same molecules: **[ran]**

| Introns with one and the same line | Genes | Contig | First intron start | Last intron end | Molecules under the first rule | Lost | Top break | With it | Class |
|---:|---:|---|---:|---:|---:|---:|---|---:|---|
| 14 | 14 | `NC_004354.4` | 22,143,418 | 22,252,014 | 61 | 61 | an insertion of 3 on the left, after a run of 2 | 61 | `90_or_more` |
| 5 | 5 | `NC_004354.4` | 20,182,692 | 20,229,139 | 32 | 31 | an insertion of 2 on the left, after a run of 2 | 14 | `under_50` |
| 2 | 2 | `NT_033777.3` | 8,246,401 | 8,246,454 | 57 | 56 | an insertion of 1 on the left, after a run of 3 | 56 | `90_or_more` |

The top break of the most introns, an insertion of 3 on the left, after a run of 2, is the top break of 21 of the 84 introns with 90% or more and no tie. They are introns of 21 genes: 21 on `NC_004354.4`, between 22,143,418 and 22,252,014. **[ran]**

**The 1 tied intron, apart,** with every break that ties (`long/aligned.lost_breaks.tsv`). The share of such an intron is that of each of these breaks, and the line names only the first of them. A molecule with two breaks is on two lines, so the lines of an intron are not added: **[ran]**

| Gene | Contig | Intron start | Intron end | Lost | Class | Tied | Side | Ends with | Length | Run | Lost molecules with it | With it and no other |
|---|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|
| `CG12359` | `NC_004354.4` | 19,203,992 | 19,204,063 | 12 | `50_to_90` | 2 | `left` | `D` | 199 | 1 | 9 | 0 |
| `CG12359` | `NC_004354.4` | 19,203,992 | 19,204,063 | 12 | `50_to_90` | 2 | `right` | `D` | 1 | 4 | 9 | 0 |

**10 examples, as the check prints them** on its lines that begin with `example: gapless_1:gapless_5`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `long/aligned.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `CG32708` | `NC_004354.4` | 9,086,319 | 9,086,396 | 824 | 1 | 823 | no | 17 | `left` | `I` | 4 | 3 | 1 | 551 | 110 | 162 | 661 of 823 | 0.8032 | `50_to_90` |
| most molecules lost | `CG4118` | `NT_037436.4` | 16,577,313 | 16,577,382 | 458 | 7 | 451 | no | 4 | `right` | `I` | 1 | 1 | 1 | 430 | 19 | 2 | 449 of 451 | 0.9956 | `90_or_more` |
| most molecules lost | `CG1651` | `NC_004353.4` | 115,203 | 115,257 | 337 | 0 | 337 | no | 11 | `right` | `I` | 5 | 3 | 1 | 0 | 215 | 122 | 215 of 337 | 0.6380 | `50_to_90` |
| most molecules lost | `CG1455` | `NT_033777.3` | 31,043,471 | 31,043,717 | 235 | 2 | 233 | no | 6 | `right` | `D` | 4 | 3 | 1 | 0 | 232 | 1 | 232 of 233 | 0.9957 | `90_or_more` |
| most molecules lost | `CG2999` | `NC_004353.4` | 906,998 | 907,073 | 222 | 1 | 221 | no | 4 | `right` | `I` | 8 | 4 | 1 | 114 | 0 | 107 | 114 of 221 | 0.5158 | `50_to_90` |
| lowest share | `CG18000` | `NC_004354.4` | 20,229,073 | 20,229,139 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG32823` | `NC_004354.4` | 20,190,416 | 20,190,482 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG33497` | `NC_004354.4` | 20,182,692 | 20,182,758 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG46275` | `NC_004354.4` | 20,198,132 | 20,198,198 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG46276` | `NC_004354.4` | 20,205,856 | 20,205,922 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |

**As context, the 207 introns that keep the call:** 49 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 158, which lose 3,533 molecules together: 68 with the top break on 90% or more of the lost molecules (1 of them tied); 68 with the top break on 50% to under 90% of the lost molecules (19 of them tied); 22 with the top break on under 50% of the lost molecules (11 of them tied). **[ran]**

The breaks of the 31 tied introns among them are in `long/aligned.lost_breaks.tsv`. No top break is tallied by kind for the introns that keep the call, so they are not listed here. **[ran]**

**7 introns lose half of their molecules or more and stay called** (`lost` is half of the support under `gapless_1` or more), a line for each: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32580` | `NC_004354.4` | 16,030,134 | 16,030,304 | 619 | 93 | 526 | yes | 43 | `left` | `D` | 120 | 3 | 1 | 100 | 411 | 15 | 511 of 526 | 0.9715 | `90_or_more` |
| `CG32580` | `NC_004354.4` | 16,053,435 | 16,053,607 | 586 | 105 | 481 | yes | 34 | `left` | `D` | 112 | 2 | 1 | 0 | 240 | 241 | 240 of 481 | 0.4990 | `under_50` |
| `CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | 518 | 66 | 452 | yes | 26 | `left` | `D` | 12 | 4 | 1 | 131 | 315 | 6 | 446 of 452 | 0.9867 | `90_or_more` |
| `CG32580` | `NC_004354.4` | 16,048,677 | 16,049,412 | 351 | 18 | 333 | yes | 22 | `left` | `D` | 132 | 1 | 1 | 95 | 70 | 168 | 165 of 333 | 0.4955 | `under_50` |
| `CG32580` | `NC_004354.4` | 16,031,425 | 16,031,489 | 288 | 20 | 268 | yes | 27 | `left` | `D` | 1 | 1 | 1 | 1 | 96 | 171 | 97 of 268 | 0.3619 | `under_50` |
| `CG11958` | `NT_033777.3` | 29,316,170 | 29,316,236 | 279 | 120 | 159 | yes | 4 | `left` | `D` | 1 | 2 | 1 | 2 | 156 | 1 | 158 of 159 | 0.9937 | `90_or_more` |
| `CG1403` | `NC_004354.4` | 21,359,705 | 21,359,770 | 164 | 11 | 153 | yes | 2 | `left` | `I` | 3 | 2 | 2 | 1 | 151 | 1 | 152 of 153 | 0.9935 | `90_or_more` |

#### From the nominated condition: `aligned_5_and_boundary_aligned` to `gapless_5`

**101 introns of the 308 that `aligned_5_and_boundary_aligned` calls lose the call under `gapless_5`,** with 11,281 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 86 with the top break on 90% or more of the lost molecules (1 of them tied); 8 with the top break on 50% to under 90% of the lost molecules (1 of them tied); 7 with the top break on under 50% of the lost molecules (2 of them tied). **[ran]**

**The top breaks of those 85 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `junction` | 7 | `I` | 61 | 1 | 33 | 0 | 7 |
| `left` | 53 | `D` | 24 | 2 | 10 | 1 | 23 |
| `right` | 25 |  |  | 3 | 34 | 2 | 36 |
|  |  |  |  | 4 | 2 | 3 | 14 |
|  |  |  |  | 5 | 4 | 4 | 5 |
|  |  |  |  | 6 | 1 |  |  |
|  |  |  |  | 8 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 3 on the left, after a run of 2, at 21 introns; an insertion of 1 on the right, after a run of 2, at 5 introns; a deletion of 1 on the left, after a run of 1, at 4 introns; a deletion of 1 on the left, after a run of 2, at 4 introns; an insertion of 1 between the two bases at the junction, at 3 introns. **[ran]**

**Introns with one and the same line, `aligned_5_and_boundary_aligned` to `gapless_5`.** 21 introns that lose the call have a line that is the same as that of another in every column but the gene and the position, in 3 groups. An intron is counted once in every tally of this report. The tables have no name of a molecule, so they do not say whether the introns of a group have the same molecules: **[ran]**

| Introns with one and the same line | Genes | Contig | First intron start | Last intron end | Molecules under the first rule | Lost | Top break | With it | Class |
|---:|---:|---|---:|---:|---:|---:|---|---:|---|
| 14 | 14 | `NC_004354.4` | 22,143,418 | 22,252,014 | 61 | 61 | an insertion of 3 on the left, after a run of 2 | 61 | `90_or_more` |
| 5 | 5 | `NC_004354.4` | 20,182,692 | 20,229,139 | 32 | 31 | an insertion of 2 on the left, after a run of 2 | 14 | `under_50` |
| 2 | 2 | `NT_033777.3` | 8,246,401 | 8,246,454 | 57 | 56 | an insertion of 1 on the left, after a run of 3 | 56 | `90_or_more` |

The top break of the most introns, an insertion of 3 on the left, after a run of 2, is the top break of 21 of the 85 introns with 90% or more and no tie. They are introns of 21 genes: 21 on `NC_004354.4`, between 22,143,418 and 22,252,014. **[ran]**

**The 4 tied introns, apart,** with every break that ties (`long/aligned.lost_breaks.tsv`). The share of such an intron is that of each of these breaks, and the line names only the first of them. A molecule with two breaks is on two lines, so the lines of an intron are not added: **[ran]**

| Gene | Contig | Intron start | Intron end | Lost | Class | Tied | Side | Ends with | Length | Run | Lost molecules with it | With it and no other |
|---|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|
| `CG14213` | `NC_004354.4` | 19,639,394 | 19,639,454 | 199 | `90_or_more` | 2 | `left` | `I` | 1 | 1 | 197 | 0 |
| `CG14213` | `NC_004354.4` | 19,639,394 | 19,639,454 | 199 | `90_or_more` | 2 | `right` | `I` | 8 | 2 | 197 | 0 |
| `CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 10 | `under_50` | 2 | `left` | `D` | 3 | 4 | 4 | 3 |
| `CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 10 | `under_50` | 2 | `left` | `D` | 5 | 4 | 4 | 4 |
| `CG6372` | `NT_037436.4` | 8,618,499 | 8,618,555 | 10 | `50_to_90` | 2 | `junction` | `I` | 2 | 0 | 7 | 0 |
| `CG6372` | `NT_037436.4` | 8,618,499 | 8,618,555 | 10 | `50_to_90` | 2 | `left` | `I` | 2 | 1 | 7 | 0 |
| `CG9463` | `NT_033779.5` | 8,766,597 | 8,766,659 | 10 | `under_50` | 3 | `left` | `D` | 2 | 2 | 4 | 0 |
| `CG9463` | `NT_033779.5` | 8,766,597 | 8,766,659 | 10 | `under_50` | 3 | `left` | `D` | 2 | 3 | 4 | 4 |
| `CG9463` | `NT_033779.5` | 8,766,597 | 8,766,659 | 10 | `under_50` | 3 | `right` | `I` | 5 | 4 | 4 | 0 |

**10 examples, as the check prints them** on its lines that begin with `example: aligned_5_and_boundary_aligned:gapless_5`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `long/aligned.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `CG32708` | `NC_004354.4` | 9,086,319 | 9,086,396 | 824 | 1 | 823 | no | 18 | `left` | `I` | 4 | 3 | 1 | 550 | 111 | 162 | 661 of 823 | 0.8032 | `50_to_90` |
| most molecules lost | `CG4118` | `NT_037436.4` | 16,577,313 | 16,577,382 | 458 | 7 | 451 | no | 4 | `right` | `I` | 1 | 1 | 1 | 430 | 19 | 2 | 449 of 451 | 0.9956 | `90_or_more` |
| most molecules lost | `CG1651` | `NC_004353.4` | 115,203 | 115,257 | 224 | 0 | 224 | no | 10 | `right` | `I` | 5 | 3 | 1 | 0 | 215 | 9 | 215 of 224 | 0.9598 | `90_or_more` |
| most molecules lost | `CG8331` | `NT_033778.4` | 14,170,723 | 14,172,289 | 230 | 8 | 222 | no | 3 | `right` | `I` | 1 | 2 | 1 | 221 | 0 | 1 | 221 of 222 | 0.9955 | `90_or_more` |
| most molecules lost | `CG2999` | `NC_004353.4` | 906,998 | 907,073 | 222 | 1 | 221 | no | 4 | `right` | `I` | 8 | 4 | 1 | 114 | 0 | 107 | 114 of 221 | 0.5158 | `50_to_90` |
| lowest share | `CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 10 | 0 | 10 | no | 4 | `left` | `D` | 3 | 4 | 2 | 3 | 1 | 6 | 4 of 10 | 0.4000 | `under_50` |
| lowest share | `CG9463` | `NT_033779.5` | 8,766,597 | 8,766,659 | 10 | 0 | 10 | no | 5 | `left` | `D` | 2 | 2 | 3 | 0 | 4 | 6 | 4 of 10 | 0.4000 | `under_50` |
| lowest share | `CG18000` | `NC_004354.4` | 20,229,073 | 20,229,139 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG32823` | `NC_004354.4` | 20,190,416 | 20,190,482 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG33497` | `NC_004354.4` | 20,182,692 | 20,182,758 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |

**As context, the 207 introns that keep the call:** 45 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 162, which lose 2,747 molecules together: 64 with the top break on 90% or more of the lost molecules (2 of them tied); 73 with the top break on 50% to under 90% of the lost molecules (21 of them tied); 25 with the top break on under 50% of the lost molecules (10 of them tied). **[ran]**

The breaks of the 33 tied introns among them are in `long/aligned.lost_breaks.tsv`. No top break is tallied by kind for the introns that keep the call, so they are not listed here. **[ran]**

**6 introns lose half of their molecules or more and stay called** (`lost` is half of the support under `aligned_5_and_boundary_aligned` or more), a line for each: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32580` | `NC_004354.4` | 16,030,134 | 16,030,304 | 460 | 93 | 367 | yes | 22 | `left` | `D` | 1 | 3 | 1 | 229 | 22 | 116 | 251 of 367 | 0.6839 | `50_to_90` |
| `CG32580` | `NC_004354.4` | 16,048,677 | 16,049,412 | 265 | 18 | 247 | yes | 22 | `left` | `D` | 1 | 1 | 1 | 17 | 83 | 147 | 100 of 247 | 0.4049 | `under_50` |
| `CG32580` | `NC_004354.4` | 16,031,425 | 16,031,489 | 249 | 20 | 229 | yes | 23 | `left` | `D` | 1 | 1 | 1 | 1 | 96 | 132 | 97 of 229 | 0.4236 | `under_50` |
| `CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | 253 | 66 | 187 | yes | 9 | `right` | `I` | 1 | 1 | 1 | 22 | 58 | 107 | 80 of 187 | 0.4278 | `under_50` |
| `CG11958` | `NT_033777.3` | 29,316,170 | 29,316,236 | 278 | 120 | 158 | yes | 3 | `left` | `D` | 1 | 2 | 1 | 2 | 156 | 0 | 158 of 158 | 1.0000 | `90_or_more` |
| `CG1403` | `NC_004354.4` | 21,359,705 | 21,359,770 | 164 | 11 | 153 | yes | 2 | `left` | `I` | 3 | 2 | 2 | 1 | 151 | 1 | 152 of 153 | 0.9935 | `90_or_more` |


### A flank of three

#### A flank of three: `gapless_1` to `gapless_3`

**78 introns of the 307 that `gapless_1` calls lose the call under `gapless_3`,** with 8,002 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 65 with the top break on 90% or more of the lost molecules; 8 with the top break on 50% to under 90% of the lost molecules; 5 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 65 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `left` | 47 | `I` | 42 | 1 | 23 | 1 | 26 |
| `right` | 18 | `D` | 23 | 2 | 7 | 2 | 39 |
|  |  |  |  | 3 | 30 |  |  |
|  |  |  |  | 4 | 1 |  |  |
|  |  |  |  | 5 | 3 |  |  |
|  |  |  |  | 6 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 3 on the left, after a run of 2, at 22 introns; an insertion of 1 on the right, after a run of 2, at 5 introns; a deletion of 1 on the left, after a run of 1, at 4 introns; a deletion of 1 on the left, after a run of 2, at 4 introns; an insertion of 1 on the left, after a run of 1, at 4 introns. **[ran]**

**Introns with one and the same line, `gapless_1` to `gapless_3`.** 19 introns that lose the call have a line that is the same as that of another in every column but the gene and the position, in 2 groups. An intron is counted once in every tally of this report. The tables have no name of a molecule, so they do not say whether the introns of a group have the same molecules: **[ran]**

| Introns with one and the same line | Genes | Contig | First intron start | Last intron end | Molecules under the first rule | Lost | Top break | With it | Class |
|---:|---:|---|---:|---:|---:|---:|---|---:|---|
| 14 | 14 | `NC_004354.4` | 22,143,418 | 22,252,014 | 61 | 61 | an insertion of 3 on the left, after a run of 2 | 61 | `90_or_more` |
| 5 | 5 | `NC_004354.4` | 20,182,692 | 20,229,139 | 32 | 30 | an insertion of 2 on the left, after a run of 2 | 14 | `under_50` |

The top break of the most introns, an insertion of 3 on the left, after a run of 2, is the top break of 22 of the 65 introns with 90% or more and no tie. They are introns of 22 genes: 21 on `NC_004354.4`, between 22,143,418 and 22,252,014; 1 on `NT_033779.5`, between 5,635,785 and 5,636,733. **[ran]**

No intron of these has a tie. **[ran]**

**10 examples, as the check prints them** on its lines that begin with `example: gapless_1:gapless_3`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `long/aligned.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `CG4118` | `NT_037436.4` | 16,577,313 | 16,577,382 | 458 | 8 | 450 | no | 2 | `right` | `I` | 1 | 1 | 1 | 448 | 1 | 1 | 449 of 450 | 0.9978 | `90_or_more` |
| most molecules lost | `CG1651` | `NC_004353.4` | 115,203 | 115,257 | 337 | 0 | 337 | no | 6 | `left` | `I` | 4 | 1 | 1 | 181 | 27 | 129 | 208 of 337 | 0.6172 | `50_to_90` |
| most molecules lost | `CG1455` | `NT_033777.3` | 31,043,471 | 31,043,717 | 235 | 2 | 233 | no | 4 | `left` | `D` | 3 | 1 | 1 | 229 | 2 | 2 | 231 of 233 | 0.9914 | `90_or_more` |
| most molecules lost | `CG8331` | `NT_033778.4` | 14,170,723 | 14,172,289 | 229 | 8 | 221 | no | 1 | `right` | `I` | 1 | 2 | 1 | 221 | 0 | 0 | 221 of 221 | 1.0000 | `90_or_more` |
| most molecules lost | `CG13325` | `NT_033778.4` | 13,124,929 | 13,124,986 | 224 | 4 | 220 | no | 2 | `right` | `D` | 1 | 2 | 1 | 217 | 0 | 3 | 217 of 220 | 0.9864 | `90_or_more` |
| lowest share | `CG18000` | `NC_004354.4` | 20,229,073 | 20,229,139 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |
| lowest share | `CG32823` | `NC_004354.4` | 20,190,416 | 20,190,482 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |
| lowest share | `CG33497` | `NC_004354.4` | 20,182,692 | 20,182,758 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |
| lowest share | `CG46275` | `NC_004354.4` | 20,198,132 | 20,198,198 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |
| lowest share | `CG46276` | `NC_004354.4` | 20,205,856 | 20,205,922 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |

**As context, the 229 introns that keep the call:** 103 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 126, which lose 1,299 molecules together: 68 with the top break on 90% or more of the lost molecules (1 of them tied); 52 with the top break on 50% to under 90% of the lost molecules (15 of them tied); 6 with the top break on under 50% of the lost molecules (5 of them tied). **[ran]**

The breaks of the 21 tied introns among them are in `long/aligned.lost_breaks.tsv`. No top break is tallied by kind for the introns that keep the call, so they are not listed here. **[ran]**

**2 introns lose half of their molecules or more and stay called** (`lost` is half of the support under `gapless_1` or more), a line for each: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG11958` | `NT_033777.3` | 29,316,170 | 29,316,236 | 279 | 120 | 159 | yes | 2 | `left` | `D` | 1 | 2 | 1 | 158 | 0 | 1 | 158 of 159 | 0.9937 | `90_or_more` |
| `CG1403` | `NC_004354.4` | 21,359,705 | 21,359,770 | 164 | 12 | 152 | yes | 1 | `left` | `I` | 3 | 2 | 1 | 152 | 0 | 0 | 152 of 152 | 1.0000 | `90_or_more` |


### Three lines that the review named

**Line 648 of the long reads** (`CG32506`, stratum `flank`, `NC_004354.4` 20,461,597 to 20,461,650): **[ran]**

- `gapless_1` to `gapless_3`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32506` | `NC_004354.4` | 20,461,597 | 20,461,650 | 189 | 0 | 189 | no | 2 | `left` | `D` | 3 | 2 | 1 | 188 | 0 | 1 | 188 of 189 | 0.9947 | `90_or_more` |

Its 2 breaks (`long/aligned.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `D` | 3 | 2 | 188 | 99.5% | 188 | 376 |
| `left` | `D` | 6 | 2 | 1 | 0.5% | 1 | 2 |

- `gapless_1` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32506` | `NC_004354.4` | 20,461,597 | 20,461,650 | 189 | 0 | 189 | no | 2 | `left` | `D` | 3 | 2 | 1 | 188 | 0 | 1 | 188 of 189 | 0.9947 | `90_or_more` |

Its 2 breaks (`long/aligned.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `D` | 3 | 2 | 188 | 99.5% | 188 | 376 |
| `left` | `D` | 6 | 2 | 1 | 0.5% | 1 | 2 |

- `aligned_5_and_boundary_aligned` to `gapless_5`: **no line.** `aligned_5_and_boundary_aligned` does not call this intron. **[ran]**

**Line 693 of the long reads** (`CG32744`, stratum `flank`, `NC_004354.4` 6,278,754 to 6,279,135): **[ran]**

- `gapless_1` to `gapless_3`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32744` | `NC_004354.4` | 6,278,754 | 6,279,135 | 168 | 0 | 168 | no | 1 | `right` | `D` | 5 | 1 | 1 | 168 | 0 | 0 | 168 of 168 | 1.0000 | `90_or_more` |

Its 1 break (`long/aligned.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `right` | `D` | 5 | 1 | 168 | 100.0% | 168 | 330 |

- `gapless_1` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32744` | `NC_004354.4` | 6,278,754 | 6,279,135 | 168 | 0 | 168 | no | 2 | `right` | `D` | 5 | 1 | 1 | 158 | 10 | 0 | 168 of 168 | 1.0000 | `90_or_more` |

Its 2 breaks (`long/aligned.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `right` | `D` | 5 | 1 | 168 | 100.0% | 158 | 330 |
| `left` | `D` | 1 | 3 | 10 | 6.0% | 0 | 19 |

- `aligned_5_and_boundary_aligned` to `gapless_5`: **no line.** `aligned_5_and_boundary_aligned` does not call this intron. **[ran]**

**Line 661 of the long reads** (`CG32580`, `NC_004354.4` 16,048,677 to 16,049,412). The specification says 351 molecules under `gapless_1`, 265 under the nominated condition, and 18 under `gapless_5`, so 333 lost from the first and 247 from the second. The run found 351, 265, 18, 333, and 247: holds. Its lines and its breaks: **[ran]**

- `gapless_1` to `gapless_3`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32580` | `NC_004354.4` | 16,048,677 | 16,049,412 | 351 | 194 | 157 | yes | 9 | `left` | `D` | 132 | 1 | 1 | 95 | 28 | 34 | 123 of 157 | 0.7834 | `50_to_90` |

Its 9 breaks (`long/aligned.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `D` | 132 | 1 | 123 | 78.3% | 95 | 949 |
| `left` | `D` | 1 | 1 | 52 | 33.1% | 15 | 73 |
| `left` | `D` | 417 | 2 | 26 | 16.6% | 5 | 26 |
| `left` | `I` | 6 | 2 | 2 | 1.3% | 2 | 2 |
| `left` | `D` | 132 | 2 | 1 | 0.6% | 0 | 1 |
| `left` | `I` | 1 | 1 | 1 | 0.6% | 0 | 1 |
| `left` | `I` | 2 | 2 | 1 | 0.6% | 0 | 2 |
| `right` | `D` | 1 | 2 | 1 | 0.6% | 0 | 1 |
| `right` | `I` | 3 | 2 | 1 | 0.6% | 0 | 2 |

- `gapless_1` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32580` | `NC_004354.4` | 16,048,677 | 16,049,412 | 351 | 18 | 333 | yes | 22 | `left` | `D` | 132 | 1 | 1 | 95 | 70 | 168 | 165 of 333 | 0.4955 | `under_50` |

Its 22 breaks (`long/aligned.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `D` | 132 | 1 | 165 | 49.5% | 95 | 1,140 |
| `left` | `D` | 1 | 1 | 110 | 33.0% | 15 | 181 |
| `left` | `I` | 2 | 4 | 68 | 20.4% | 50 | 72 |
| `left` | `D` | 417 | 2 | 67 | 20.1% | 5 | 67 |
| `left` | `D` | 3 | 4 | 55 | 16.5% | 1 | 97 |
| `left` | `I` | 4 | 4 | 53 | 15.9% | 30 | 66 |
| `right` | `I` | 4 | 4 | 41 | 12.3% | 0 | 65 |
| `left` | `D` | 2 | 4 | 40 | 12.0% | 0 | 63 |
| `left` | `I` | 1 | 3 | 4 | 1.2% | 0 | 5 |
| `left` | `I` | 6 | 2 | 3 | 0.9% | 2 | 3 |
| `right` | `D` | 1 | 2 | 3 | 0.9% | 0 | 4 |
| `left` | `I` | 1 | 1 | 2 | 0.6% | 0 | 3 |

The table shows the 12 breaks with the most molecules, of 22. All are in `long/aligned.lost_breaks.tsv`. **[ran]**

- `aligned_5_and_boundary_aligned` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32580` | `NC_004354.4` | 16,048,677 | 16,049,412 | 265 | 18 | 247 | yes | 22 | `left` | `D` | 1 | 1 | 1 | 17 | 83 | 147 | 100 of 247 | 0.4049 | `under_50` |

Its 22 breaks (`long/aligned.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `D` | 1 | 1 | 100 | 40.5% | 17 | 168 |
| `junction` | `I` | 3 | 0 | 75 | 30.4% | 2 | 111 |
| `left` | `I` | 2 | 4 | 68 | 27.5% | 38 | 72 |
| `right` | `I` | 1 | 2 | 66 | 26.7% | 0 | 89 |
| `junction` | `I` | 2 | 0 | 65 | 26.3% | 0 | 96 |
| `left` | `D` | 3 | 4 | 55 | 22.3% | 7 | 97 |
| `left` | `I` | 4 | 4 | 53 | 21.5% | 22 | 66 |
| `right` | `I` | 4 | 4 | 41 | 16.6% | 0 | 65 |
| `left` | `D` | 2 | 4 | 40 | 16.2% | 0 | 63 |
| `left` | `D` | 1 | 4 | 20 | 8.1% | 0 | 22 |
| `left` | `I` | 1 | 3 | 4 | 1.6% | 0 | 5 |
| `left` | `I` | 6 | 2 | 3 | 1.2% | 1 | 3 |

The table shows the 12 breaks with the most molecules, of 22. All are in `long/aligned.lost_breaks.tsv`. **[ran]**


### The introns of the draw

**The fifteen introns of the draw:** 7 of the 15 are called under `gapless_1` and have a line from it, 3 of those also under the nominated condition, and 8 have no line under either rule, since neither calls them. An intron without a line is given as "no line", and not as a zero: **[ran]**

| Line of the draw | Selection | Stratum | Gene | Contig | Intron start | Intron end | Line under `gapless_1` | Line under `aligned_5_and_boundary_aligned` |
|---|---|---|---|---|---:|---:|---|---|
| 732 | `draw` | `cross` | `CG33236` | `NC_004354.4` | 14,061,328 | 14,061,384 | no line | no line |
| 184 | `draw` | `cross` | `CG12819` | `NT_033777.3` | 10,337,160 | 10,337,221 | no line | no line |
| 1345 | `draw` | `cross` | `CG8799` | `NT_033778.4` | 9,391,421 | 9,391,476 | no line | no line |
| 842 | `draw` | `boundary` | `CG40196` | `NT_033778.4` | 1,516,662 | 1,521,331 | no line | no line |
| 848 | `draw` | `boundary` | `CG4021` | `NT_033778.4` | 21,774,519 | 21,774,589 | no line | no line |
| 603 | `draw` | `boundary` | `CG31668` | `NT_033779.5` | 2,205,868 | 2,205,933 | no line | no line |
| 648 | `draw` | `flank` | `CG32506` | `NC_004354.4` | 20,461,597 | 20,461,650 | yes | no line |
| 693 | `draw` | `flank` | `CG32744` | `NC_004354.4` | 6,278,754 | 6,279,135 | yes | no line |
| 159 | `draw` | `flank` | `CG12359` | `NC_004354.4` | 19,203,992 | 19,204,063 | yes | no line |
| 661 | `draw` | `underhalf` | `CG32580` | `NC_004354.4` | 16,048,677 | 16,049,412 | yes | yes |
| 335 | `draw` | `underhalf` | `CG1651` | `NC_004353.4` | 115,203 | 115,257 | yes | yes |
| 148 | `draw` | `underhalf` | `CG12101` | `NC_004354.4` | 11,111,412 | 11,111,474 | yes | yes |
| 669 | `singleton` | `joint` | `CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | yes | no line |
| 480 | `targeted` | `boundary` | `CG2033` | `NC_004354.4` | 13,337,540 | 13,337,602 | no line | no line |
| 533 | `targeted` | `boundary` | `CG3019` | `NC_004354.4` | 1,033,408 | 1,040,986 | no line | no line |

The lines that there are, each pair of rules apart (`long/aligned.lost.tsv`): **[ran]**

| Line of the draw | Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 648 | `gapless_1` to `gapless_3` | 189 | 0 | 189 | no | 2 | `left` | `D` | 3 | 2 | 1 | 188 | 0 | 1 | 188 of 189 | 0.9947 | `90_or_more` |
| 648 | `gapless_1` to `gapless_5` | 189 | 0 | 189 | no | 2 | `left` | `D` | 3 | 2 | 1 | 188 | 0 | 1 | 188 of 189 | 0.9947 | `90_or_more` |
| 693 | `gapless_1` to `gapless_3` | 168 | 0 | 168 | no | 1 | `right` | `D` | 5 | 1 | 1 | 168 | 0 | 0 | 168 of 168 | 1.0000 | `90_or_more` |
| 693 | `gapless_1` to `gapless_5` | 168 | 0 | 168 | no | 2 | `right` | `D` | 5 | 1 | 1 | 158 | 10 | 0 | 168 of 168 | 1.0000 | `90_or_more` |
| 159 | `gapless_1` to `gapless_3` | 12 | 0 | 12 | no | 2 | `left` | `D` | 199 | 1 | 1 | 9 | 0 | 3 | 9 of 12 | 0.7500 | `50_to_90` |
| 159 | `gapless_1` to `gapless_5` | 12 | 0 | 12 | no | 3 | `left` | `D` | 199 | 1 | 2 | 0 | 9 | 3 | 9 of 12 | 0.7500 | `50_to_90` |
| 661 | `gapless_1` to `gapless_3` | 351 | 194 | 157 | yes | 9 | `left` | `D` | 132 | 1 | 1 | 95 | 28 | 34 | 123 of 157 | 0.7834 | `50_to_90` |
| 661 | `gapless_1` to `gapless_5` | 351 | 18 | 333 | yes | 22 | `left` | `D` | 132 | 1 | 1 | 95 | 70 | 168 | 165 of 333 | 0.4955 | `under_50` |
| 661 | `aligned_5_and_boundary_aligned` to `gapless_5` | 265 | 18 | 247 | yes | 22 | `left` | `D` | 1 | 1 | 1 | 17 | 83 | 147 | 100 of 247 | 0.4049 | `under_50` |
| 335 | `gapless_1` to `gapless_3` | 337 | 0 | 337 | no | 6 | `left` | `I` | 4 | 1 | 1 | 181 | 27 | 129 | 208 of 337 | 0.6172 | `50_to_90` |
| 335 | `gapless_1` to `gapless_5` | 337 | 0 | 337 | no | 11 | `right` | `I` | 5 | 3 | 1 | 0 | 215 | 122 | 215 of 337 | 0.6380 | `50_to_90` |
| 335 | `aligned_5_and_boundary_aligned` to `gapless_5` | 224 | 0 | 224 | no | 10 | `right` | `I` | 5 | 3 | 1 | 0 | 215 | 9 | 215 of 224 | 0.9598 | `90_or_more` |
| 148 | `gapless_1` to `gapless_3` | 139 | 0 | 139 | no | 2 | `right` | `D` | 3 | 2 | 1 | 138 | 0 | 1 | 138 of 139 | 0.9928 | `90_or_more` |
| 148 | `gapless_1` to `gapless_5` | 139 | 0 | 139 | no | 3 | `left` | `I` | 3 | 3 | 1 | 0 | 139 | 0 | 139 of 139 | 1.0000 | `90_or_more` |
| 148 | `aligned_5_and_boundary_aligned` to `gapless_5` | 139 | 0 | 139 | no | 3 | `left` | `I` | 3 | 3 | 1 | 0 | 139 | 0 | 139 of 139 | 1.0000 | `90_or_more` |
| 669 | `gapless_1` to `gapless_3` | 157 | 157 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 669 | `gapless_1` to `gapless_5` | 157 | 0 | 157 | no | 13 | `left` | `D` | 21 | 3 | 1 | 30 | 126 | 1 | 156 of 157 | 0.9936 | `90_or_more` |

**The sites of run report 014** (`docs/dev/run-reports/014/long/inspect.sites.tsv`), as run 014 named them `drawn`, `candidate`, and `context`: the lines that there are, each pair of rules apart. **No form is named as the copied one,** and a break names no boundary. The table: **[ran]**

| Line of the draw | Gene | Relation in run 014 | Site start | Site end | Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `gapless_1` to `gapless_3` | 166 | 163 | 3 | yes | 3 | `right` | `D` | 1 | 2 | 3 | 1 | 0 | 2 | 1 of 3 | 0.3333 | `under_50` |
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `gapless_1` to `gapless_5` | 166 | 159 | 7 | yes | 4 | `left` | `D` | 1 | 3 | 1 | 4 | 0 | 3 | 4 of 7 | 0.5714 | `50_to_90` |
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `aligned_5_and_boundary_aligned` to `gapless_5` | 166 | 159 | 7 | yes | 4 | `left` | `D` | 1 | 3 | 1 | 4 | 0 | 3 | 4 of 7 | 0.5714 | `50_to_90` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `gapless_1` to `gapless_3` | 166 | 165 | 1 | yes | 1 | `right` | `I` | 1 | 1 | 1 | 1 | 0 | 0 | 1 of 1 | 1.0000 | `90_or_more` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `gapless_1` to `gapless_5` | 166 | 163 | 3 | yes | 3 | `right` | `I` | 1 | 1 | 3 | 1 | 0 | 2 | 1 of 3 | 0.3333 | `under_50` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `aligned_5_and_boundary_aligned` to `gapless_5` | 166 | 163 | 3 | yes | 3 | `right` | `I` | 1 | 1 | 3 | 1 | 0 | 2 | 1 of 3 | 0.3333 | `under_50` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,610 | `aligned_5_and_boundary_aligned` to `gapless_5` | 166 | 0 | 166 | no | 5 | `junction` | `I` | 4 | 0 | 1 | 162 | 3 | 1 | 165 of 166 | 0.9940 | `90_or_more` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `gapless_1` to `gapless_3` | 77 | 77 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `gapless_1` to `gapless_5` | 77 | 77 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `aligned_5_and_boundary_aligned` to `gapless_5` | 77 | 77 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |

**No line:** the `drawn` site of `CG2033` from 13,337,540 to 13,337,602 under `gapless_1`; the `drawn` site of `CG2033` from 13,337,540 to 13,337,602 under `aligned_5_and_boundary_aligned`; the `candidate` site of `CG2033` from 13,337,540 to 13,337,610 under `gapless_1`; the `drawn` site of `CG3019` from 1,033,408 to 1,040,986 under `gapless_1`; the `drawn` site of `CG3019` from 1,033,408 to 1,040,986 under `aligned_5_and_boundary_aligned`. The rule to start from does not call that site, so it has no line, and no zero is written for it. **[ran]**


## 8. Step B, part S: the same on the pairs of ISO1, rows of run 013

**A molecule is a pair here,** and its breaks are those of the rows of both mates that pass the rule to start from. The genes of this part have the prefix `Dmel_` in the tables. **[read]** (the specification, and the tables)

### What the commands printed

The comparison printed, on standard error (`provenance/run-logs/B.compare.txt`): **[ran]**

```
as_now: 0 of 100269 rows rejected, 0 of 54447 molecules at an intron lost, 184 of 184 introns still called
aligned_1: 2072 of 100269 rows rejected, 1517 of 54447 molecules at an intron lost, 183 of 184 introns still called
aligned_5: 4225 of 100269 rows rejected, 3083 of 54447 molecules at an intron lost, 177 of 184 introns still called
aligned_10: 11448 of 100269 rows rejected, 7165 of 54447 molecules at an intron lost, 168 of 184 introns still called
not_crossed: 3705 of 100269 rows rejected, 2523 of 54447 molecules at an intron lost, 182 of 184 introns still called
boundary_aligned: 5674 of 100269 rows rejected, 3465 of 54447 molecules at an intron lost, 178 of 184 introns still called
junction_held: 7276 of 100269 rows rejected, 4320 of 54447 molecules at an intron lost, 173 of 184 introns still called
aligned_1_and_not_crossed: 3987 of 100269 rows rejected, 2695 of 54447 molecules at an intron lost, 182 of 184 introns still called
aligned_5_and_not_crossed: 6060 of 100269 rows rejected, 4327 of 54447 molecules at an intron lost, 176 of 184 introns still called
aligned_5_and_boundary_aligned: 7020 of 100269 rows rejected, 4591 of 54447 molecules at an intron lost, 173 of 184 introns still called
aligned_5_and_junction_held: 8622 of 100269 rows rejected, 5446 of 54447 molecules at an intron lost, 168 of 184 introns still called
gapless_1: 7276 of 100269 rows rejected, 4320 of 54447 molecules at an intron lost, 173 of 184 introns still called
gapless_3: 19764 of 100269 rows rejected, 12998 of 54447 molecules at an intron lost, 168 of 184 introns still called
gapless_4: 20181 of 100269 rows rejected, 13310 of 54447 molecules at an intron lost, 164 of 184 introns still called
gapless_5: 20894 of 100269 rows rejected, 13890 of 54447 molecules at an intron lost, 162 of 184 introns still called
gapless_6: 21399 of 100269 rows rejected, 13987 of 54447 molecules at an intron lost, 160 of 184 introns still called
gapless_8: 24061 of 100269 rows rejected, 15882 of 54447 molecules at an intron lost, 160 of 184 introns still called
gapless_10: 24286 of 100269 rows rejected, 16030 of 54447 molecules at an intron lost, 158 of 184 introns still called
```

**Every line that `lost_adds_up.py` printed,** on standard output (`provenance/run-logs/B.adds_up.out.txt`): **[ran]**

```
holds: the 9 tables of $C/docs/dev/run-reports/015/short/aligned.run013 are those of short/aligned.run013, byte for byte
holds: the table of lost molecules has the 3 pairs of rules of the run
holds: for each pair, no intron has more molecules under the second rule, and the lines are the introns called under the first, each once
holds: on each of the 519 lines the support, the loss, and the calls add up
holds: the 147 lines of breaks are those of the 52 lines with lost molecules, and no run ends at a clip
counted: gapless_1:gapless_3: 173 introns, 5 lose the call, 8616 molecules lost, 469 at introns that lose the call and 8147 at introns that keep it
counted: gapless_1:gapless_3, the 5 introns that lose the call: 4 90_or_more, 1 50_to_90, 0 under_50, 0 no_loss
counted: gapless_1:gapless_3, the 168 introns that keep the call: 5 90_or_more, 3 50_to_90 (1 tied), 2 under_50, 158 no_loss
counted: gapless_1:gapless_5: 173 introns, 11 lose the call, 9477 molecules lost, 9225 at introns that lose the call and 252 at introns that keep it
counted: gapless_1:gapless_5, the 11 introns that lose the call: 8 90_or_more, 2 50_to_90, 1 under_50, 0 no_loss
counted: gapless_1:gapless_5, the 162 introns that keep the call: 5 90_or_more, 1 50_to_90, 1 under_50, 155 no_loss
counted: aligned_5_and_boundary_aligned:gapless_5: 173 introns, 11 lose the call, 9208 molecules lost, 8983 at introns that lose the call and 225 at introns that keep it
counted: aligned_5_and_boundary_aligned:gapless_5, the 11 introns that lose the call: 9 90_or_more, 2 50_to_90, 0 under_50, 0 no_loss
counted: aligned_5_and_boundary_aligned:gapless_5, the 162 introns that keep the call: 6 90_or_more, 2 50_to_90, 0 under_50, 154 no_loss
example: gapless_1:gapless_3, most molecules lost: Dmel_CG44666 NT_033778.4 20780707 20780808: 314 of 314 lost, 275 with the top break (0.8758), which is left D 9 1, tied 1
example: gapless_1:gapless_3, most molecules lost: Dmel_CG1651 NC_004353.4 115203 115257: 75 of 75 lost, 75 with the top break (1.0000), which is left I 9 1, tied 1
example: gapless_1:gapless_3, most molecules lost: Dmel_CR33940 NT_037436.4 19487250 19487674: 34 of 34 lost, 33 with the top break (0.9706), which is right D 7 1, tied 1
example: gapless_1:gapless_3, most molecules lost: Dmel_CG32767 NC_004354.4 5078027 5078120: 26 of 27 lost, 26 with the top break (1.0000), which is left I 3 1, tied 1
example: gapless_1:gapless_3, most molecules lost: Dmel_CG31072 NT_033777.3 26843917 26846941: 20 of 20 lost, 20 with the top break (1.0000), which is left D 1 2, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CR45851 NW_007931121.1 36404 37482: 7340 of 7340 lost, 7267 with the top break (0.9901), which is left I 3 1, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CG32580 NC_004354.4 16019348 16019639: 553 of 559 lost, 550 with the top break (0.9946), which is left D 18 4, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CG32602 NC_004354.4 14281416 14281530: 466 of 472 lost, 424 with the top break (0.9099), which is left I 1 2, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CG44666 NT_033778.4 20780707 20780808: 314 of 314 lost, 275 with the top break (0.8758), which is left D 9 1, tied 1
example: gapless_1:gapless_5, most molecules lost: Dmel_CR32865 NT_033777.3 12475690 12477264: 206 of 215 lost, 160 with the top break (0.7767), which is left D 4 1, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CG32602 NC_004354.4 14283932 14284004: 29 of 34 lost, 14 with the top break (0.4828), which is left D 6 4, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CG32767 NC_004354.4 5078027 5078120: 27 of 27 lost, 26 with the top break (0.9630), which is left I 3 1, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CR33940 NT_037436.4 19487250 19487674: 34 of 34 lost, 33 with the top break (0.9706), which is right D 7 1, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CG32602 NC_004354.4 14282191 14282248: 161 of 161 lost, 160 with the top break (0.9938), which is left D 21 3, tied 1
example: gapless_1:gapless_5, lowest share: Dmel_CG1651 NC_004353.4 115203 115257: 75 of 75 lost, 75 with the top break (1.0000), which is left I 9 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CR45851 NW_007931121.1 36404 37482: 7348 of 7348 lost, 7267 with the top break (0.9890), which is left I 3 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CG32602 NC_004354.4 14281416 14281530: 877 of 883 lost, 553 with the top break (0.6306), which is junction I 1 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CR46483 NT_037436.4 24965097 24972537: 249 of 249 lost, 249 with the top break (1.0000), which is junction I 1 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CR32865 NT_033777.3 12475690 12477264: 206 of 215 lost, 160 with the top break (0.7767), which is left D 4 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, most molecules lost: Dmel_CG1651 NC_004353.4 115203 115257: 75 of 75 lost, 75 with the top break (1.0000), which is left I 9 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG32767 NC_004354.4 5078027 5078120: 27 of 27 lost, 26 with the top break (0.9630), which is left I 3 1, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG2033 NC_004354.4 13337540 13337610: 38 of 38 lost, 37 with the top break (0.9737), which is junction I 4 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG3265 NT_033778.4 6754439 6754704: 44 of 44 lost, 43 with the top break (0.9773), which is junction I 3 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG33170 NT_037436.4 22866035 22867115: 54 of 54 lost, 53 with the top break (0.9815), which is junction I 1 0, tied 1
example: aligned_5_and_boundary_aligned:gapless_5, lowest share: Dmel_CG31072 NT_033777.3 26843917 26846941: 20 of 20 lost, 20 with the top break (1.0000), which is left D 1 2, tied 1
```

and on standard error (`provenance/run-logs/B.adds_up.txt`, which is empty): **[ran]**


**The nine lines that begin with `counted:` are above. Their first line for each pair of rules, beside the table of the specification** (the counts of this run are made here again from `short/aligned.run013.lost.tsv`): **[ran]**

| Pair of rules |  | Introns called under the first | Lose the call | Molecules lost | At introns that lose the call | At introns that keep it | Keep the call and lose no molecule |  |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `gapless_1` to `gapless_3` | the specification | 173 | 5 | 8,616 | 469 | 8,147 | 158 |  |
|  | this run | 173 | 5 | 8,616 | 469 | 8,147 | 158 | holds |
| `gapless_1` to `gapless_5` | the specification | 173 | 11 | 9,477 | 9,225 | 252 | 155 |  |
|  | this run | 173 | 11 | 9,477 | 9,225 | 252 | 155 | holds |
| `aligned_5_and_boundary_aligned` to `gapless_5` | the specification | 173 | 11 | 9,208 | 8,983 | 225 | 154 |  |
|  | this run | 173 | 11 | 9,208 | 8,983 | 225 | 154 | holds |

The introns that lose the call at a flank of five under one or the other rule to start from are 16, and 6 of them under both. The introns that either rule calls are 178. The specification says 16, 6, and 178: holds. **[ran]**


### The introns that lose the call at a flank of five

#### From `junction_held`: `gapless_1` to `gapless_5`

**11 introns of the 173 that `gapless_1` calls lose the call under `gapless_5`,** with 9,225 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 8 with the top break on 90% or more of the lost molecules; 2 with the top break on 50% to under 90% of the lost molecules; 1 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 8 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `left` | 7 | `I` | 4 | 1 | 2 | 1 | 4 |
| `right` | 1 | `D` | 4 | 3 | 2 | 2 | 2 |
|  |  |  |  | 7 | 1 | 3 | 1 |
|  |  |  |  | 9 | 1 | 4 | 1 |
|  |  |  |  | 18 | 1 |  |  |
|  |  |  |  | 21 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 3 on the left, after a run of 1, at 2 introns; a deletion of 1 on the left, after a run of 2, at 1 intron; a deletion of 18 on the left, after a run of 4, at 1 intron; a deletion of 21 on the left, after a run of 3, at 1 intron; an insertion of 1 on the left, after a run of 2, at 1 intron. **[ran]**

No intron of these has a tie. **[ran]**

**10 examples, as the check prints them** on its lines that begin with `example: gapless_1:gapless_5`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `short/aligned.run013.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,340 | 0 | 7,340 | no | 6 | `left` | `I` | 3 | 1 | 1 | 7,189 | 78 | 73 | 7,267 of 7,340 | 0.9901 | `90_or_more` |
| most molecules lost | `Dmel_CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | 559 | 6 | 553 | no | 4 | `left` | `D` | 18 | 4 | 1 | 549 | 1 | 3 | 550 of 553 | 0.9946 | `90_or_more` |
| most molecules lost | `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 472 | 6 | 466 | no | 8 | `left` | `I` | 1 | 2 | 1 | 419 | 5 | 42 | 424 of 466 | 0.9099 | `90_or_more` |
| most molecules lost | `Dmel_CG44666` | `NT_033778.4` | 20,780,707 | 20,780,808 | 314 | 0 | 314 | no | 2 | `left` | `D` | 9 | 1 | 1 | 270 | 5 | 39 | 275 of 314 | 0.8758 | `50_to_90` |
| most molecules lost | `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 215 | 9 | 206 | no | 5 | `left` | `D` | 4 | 1 | 1 | 159 | 1 | 46 | 160 of 206 | 0.7767 | `50_to_90` |
| lowest share | `Dmel_CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 34 | 5 | 29 | no | 5 | `left` | `D` | 6 | 4 | 1 | 14 | 0 | 15 | 14 of 29 | 0.4828 | `under_50` |
| lowest share | `Dmel_CG32767` | `NC_004354.4` | 5,078,027 | 5,078,120 | 27 | 0 | 27 | no | 2 | `left` | `I` | 3 | 1 | 1 | 26 | 0 | 1 | 26 of 27 | 0.9630 | `90_or_more` |
| lowest share | `Dmel_CR33940` | `NT_037436.4` | 19,487,250 | 19,487,674 | 34 | 0 | 34 | no | 2 | `right` | `D` | 7 | 1 | 1 | 33 | 0 | 1 | 33 of 34 | 0.9706 | `90_or_more` |
| lowest share | `Dmel_CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | 161 | 0 | 161 | no | 3 | `left` | `D` | 21 | 3 | 1 | 160 | 0 | 1 | 160 of 161 | 0.9938 | `90_or_more` |
| lowest share | `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 75 | 0 | 75 | no | 1 | `left` | `I` | 9 | 1 | 1 | 75 | 0 | 0 | 75 of 75 | 1.0000 | `90_or_more` |

**As context, the 162 introns that keep the call:** 155 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 7, which lose 252 molecules together: 5 with the top break on 90% or more of the lost molecules; 1 with the top break on 50% to under 90% of the lost molecules; 1 with the top break on under 50% of the lost molecules. **[ran]**

No intron loses half of its molecules or more and stays called. **[ran]**

#### From the nominated condition: `aligned_5_and_boundary_aligned` to `gapless_5`

**11 introns of the 173 that `aligned_5_and_boundary_aligned` calls lose the call under `gapless_5`,** with 8,983 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 9 with the top break on 90% or more of the lost molecules; 2 with the top break on 50% to under 90% of the lost molecules; 0 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 9 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `junction` | 5 | `I` | 8 | 1 | 4 | 0 | 5 |
| `left` | 4 | `D` | 1 | 3 | 3 | 1 | 3 |
|  |  |  |  | 4 | 1 | 2 | 1 |
|  |  |  |  | 9 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 1 between the two bases at the junction, at 3 introns; an insertion of 3 on the left, after a run of 1, at 2 introns; an insertion of 3 between the two bases at the junction, at 1 intron; an insertion of 4 between the two bases at the junction, at 1 intron; a deletion of 1 on the left, after a run of 2, at 1 intron. **[ran]**

No intron of these has a tie. **[ran]**

**10 examples, as the check prints them** on its lines that begin with `example: aligned_5_and_boundary_aligned:gapless_5`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `short/aligned.run013.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,348 | 0 | 7,348 | no | 7 | `left` | `I` | 3 | 1 | 1 | 7,178 | 89 | 81 | 7,267 of 7,348 | 0.9890 | `90_or_more` |
| most molecules lost | `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 883 | 6 | 877 | no | 8 | `junction` | `I` | 1 | 0 | 1 | 413 | 140 | 324 | 553 of 877 | 0.6306 | `50_to_90` |
| most molecules lost | `Dmel_CR46483` | `NT_037436.4` | 24,965,097 | 24,972,537 | 249 | 0 | 249 | no | 1 | `junction` | `I` | 1 | 0 | 1 | 249 | 0 | 0 | 249 of 249 | 1.0000 | `90_or_more` |
| most molecules lost | `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 215 | 9 | 206 | no | 5 | `left` | `D` | 4 | 1 | 1 | 159 | 1 | 46 | 160 of 206 | 0.7767 | `50_to_90` |
| most molecules lost | `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 75 | 0 | 75 | no | 1 | `left` | `I` | 9 | 1 | 1 | 75 | 0 | 0 | 75 of 75 | 1.0000 | `90_or_more` |
| lowest share | `Dmel_CG32767` | `NC_004354.4` | 5,078,027 | 5,078,120 | 27 | 0 | 27 | no | 2 | `left` | `I` | 3 | 1 | 1 | 26 | 0 | 1 | 26 of 27 | 0.9630 | `90_or_more` |
| lowest share | `Dmel_CG2033` | `NC_004354.4` | 13,337,540 | 13,337,610 | 38 | 0 | 38 | no | 2 | `junction` | `I` | 4 | 0 | 1 | 37 | 0 | 1 | 37 of 38 | 0.9737 | `90_or_more` |
| lowest share | `Dmel_CG3265` | `NT_033778.4` | 6,754,439 | 6,754,704 | 44 | 0 | 44 | no | 2 | `junction` | `I` | 3 | 0 | 1 | 43 | 0 | 1 | 43 of 44 | 0.9773 | `90_or_more` |
| lowest share | `Dmel_CG33170` | `NT_037436.4` | 22,866,035 | 22,867,115 | 54 | 0 | 54 | no | 2 | `junction` | `I` | 1 | 0 | 1 | 52 | 1 | 1 | 53 of 54 | 0.9815 | `90_or_more` |
| lowest share | `Dmel_CG31072` | `NT_033777.3` | 26,843,917 | 26,846,941 | 20 | 0 | 20 | no | 1 | `left` | `D` | 1 | 2 | 1 | 20 | 0 | 0 | 20 of 20 | 1.0000 | `90_or_more` |

**As context, the 162 introns that keep the call:** 154 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 8, which lose 225 molecules together: 6 with the top break on 90% or more of the lost molecules; 2 with the top break on 50% to under 90% of the lost molecules; 0 with the top break on under 50% of the lost molecules. **[ran]**

No intron loses half of its molecules or more and stays called. **[ran]**


### A flank of three

#### A flank of three: `gapless_1` to `gapless_3`

**5 introns of the 173 that `gapless_1` calls lose the call under `gapless_3`,** with 469 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 4 with the top break on 90% or more of the lost molecules; 1 with the top break on 50% to under 90% of the lost molecules; 0 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 4 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `left` | 3 | `I` | 2 | 1 | 1 | 1 | 3 |
| `right` | 1 | `D` | 2 | 3 | 1 | 2 | 1 |
|  |  |  |  | 7 | 1 |  |  |
|  |  |  |  | 9 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: a deletion of 1 on the left, after a run of 2, at 1 intron; an insertion of 3 on the left, after a run of 1, at 1 intron; an insertion of 9 on the left, after a run of 1, at 1 intron; a deletion of 7 on the right, after a run of 1, at 1 intron. **[ran]**

No intron of these has a tie. **[ran]**

**5 examples, as the check prints them** on its lines that begin with `example: gapless_1:gapless_3`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `short/aligned.run013.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `Dmel_CG44666` | `NT_033778.4` | 20,780,707 | 20,780,808 | 314 | 0 | 314 | no | 2 | `left` | `D` | 9 | 1 | 1 | 270 | 5 | 39 | 275 of 314 | 0.8758 | `50_to_90` |
| most molecules lost | `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 75 | 0 | 75 | no | 1 | `left` | `I` | 9 | 1 | 1 | 75 | 0 | 0 | 75 of 75 | 1.0000 | `90_or_more` |
| most molecules lost | `Dmel_CR33940` | `NT_037436.4` | 19,487,250 | 19,487,674 | 34 | 0 | 34 | no | 2 | `right` | `D` | 7 | 1 | 1 | 33 | 0 | 1 | 33 of 34 | 0.9706 | `90_or_more` |
| most molecules lost | `Dmel_CG32767` | `NC_004354.4` | 5,078,027 | 5,078,120 | 27 | 1 | 26 | no | 1 | `left` | `I` | 3 | 1 | 1 | 26 | 0 | 0 | 26 of 26 | 1.0000 | `90_or_more` |
| most molecules lost | `Dmel_CG31072` | `NT_033777.3` | 26,843,917 | 26,846,941 | 20 | 0 | 20 | no | 1 | `left` | `D` | 1 | 2 | 1 | 20 | 0 | 0 | 20 of 20 | 1.0000 | `90_or_more` |

**As context, the 168 introns that keep the call:** 158 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 10, which lose 8,147 molecules together: 5 with the top break on 90% or more of the lost molecules; 3 with the top break on 50% to under 90% of the lost molecules (1 of them tied); 2 with the top break on under 50% of the lost molecules. **[ran]**

The breaks of the 1 tied intron among them are in `short/aligned.run013.lost_breaks.tsv`. No top break is tallied by kind for the introns that keep the call, so they are not listed here. **[ran]**

**3 introns lose half of their molecules or more and stay called** (`lost` is half of the support under `gapless_1` or more), a line for each: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,340 | 110 | 7,230 | yes | 3 | `left` | `I` | 3 | 1 | 1 | 7,189 | 26 | 15 | 7,215 of 7,230 | 0.9979 | `90_or_more` |
| `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 472 | 23 | 449 | yes | 5 | `left` | `I` | 1 | 2 | 1 | 419 | 3 | 27 | 422 of 449 | 0.9399 | `90_or_more` |
| `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 215 | 10 | 205 | yes | 3 | `left` | `D` | 4 | 1 | 1 | 159 | 1 | 45 | 160 of 205 | 0.7805 | `50_to_90` |


### Two introns that the specification names

**`Dmel_CR45851` on `NW_007931121.1`, from 36,404 to 37,482.** The specification says 7,340 molecules under `gapless_1`, 7,348 under the nominated condition, and none under `gapless_5`, so 7,340 lost from the first and 7,348 from the second. The run found 7,340, 7,348, 0, 7,340, and 7,348: holds. Its lines and all of its breaks: **[ran]**

- `gapless_1` to `gapless_3`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,340 | 110 | 7,230 | yes | 3 | `left` | `I` | 3 | 1 | 1 | 7,189 | 26 | 15 | 7,215 of 7,230 | 0.9979 | `90_or_more` |

Its 3 breaks (`short/aligned.run013.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `I` | 3 | 1 | 7,215 | 99.8% | 7,189 | 10,066 |
| `right` | `I` | 3 | 1 | 40 | 0.6% | 15 | 40 |
| `left` | `I` | 3 | 2 | 1 | 0.0% | 0 | 1 |

- `gapless_1` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,340 | 0 | 7,340 | no | 6 | `left` | `I` | 3 | 1 | 1 | 7,189 | 78 | 73 | 7,267 of 7,340 | 0.9901 | `90_or_more` |

Its 6 breaks (`short/aligned.run013.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `I` | 3 | 1 | 7,267 | 99.0% | 7,189 | 10,118 |
| `left` | `I` | 3 | 3 | 108 | 1.5% | 57 | 110 |
| `right` | `I` | 3 | 1 | 40 | 0.5% | 15 | 40 |
| `left` | `I` | 3 | 2 | 1 | 0.0% | 0 | 1 |
| `left` | `I` | 3 | 4 | 1 | 0.0% | 0 | 1 |
| `left` | `I` | 4 | 3 | 1 | 0.0% | 1 | 2 |

- `aligned_5_and_boundary_aligned` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,348 | 0 | 7,348 | no | 7 | `left` | `I` | 3 | 1 | 1 | 7,178 | 89 | 81 | 7,267 of 7,348 | 0.9890 | `90_or_more` |

Its 7 breaks (`short/aligned.run013.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `I` | 3 | 1 | 7,267 | 98.9% | 7,178 | 10,118 |
| `left` | `I` | 3 | 3 | 108 | 1.5% | 57 | 110 |
| `right` | `I` | 3 | 1 | 40 | 0.5% | 15 | 40 |
| `junction` | `I` | 3 | 0 | 19 | 0.3% | 8 | 19 |
| `left` | `I` | 3 | 2 | 1 | 0.0% | 0 | 1 |
| `left` | `I` | 3 | 4 | 1 | 0.0% | 0 | 1 |
| `left` | `I` | 4 | 3 | 1 | 0.0% | 1 | 2 |

**`Dmel_CR46483` on `NT_037436.4`, from 24,965,097 to 24,972,537.** The specification says 249 molecules under the nominated condition and none under `gapless_1` or `gapless_5`, so a line from the nominated condition and none from `gapless_1`. The run found 249 under the nominated condition, 0 under `gapless_5`, and no line from `gapless_1`: holds. Its lines and its breaks: **[ran]**

- `gapless_1` to `gapless_3`: **no line.** `gapless_1` does not call this intron. **[ran]**

- `gapless_1` to `gapless_5`: **no line.** `gapless_1` does not call this intron. **[ran]**

- `aligned_5_and_boundary_aligned` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR46483` | `NT_037436.4` | 24,965,097 | 24,972,537 | 249 | 0 | 249 | no | 1 | `junction` | `I` | 1 | 0 | 1 | 249 | 0 | 0 | 249 of 249 | 1.0000 | `90_or_more` |

Its 1 break (`short/aligned.run013.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `junction` | `I` | 1 | 0 | 249 | 100.0% | 249 | 321 |


### The four lines of the draw that have rows on the pairs

**The four lines of `introns_of_part_s.tsv`:** 1 of the 4 is called under `gapless_1` and has a line from it, and not under the nominated condition, and 3 have no line under either rule, since neither calls them. An intron without a line is given as "no line", and not as a zero: **[ran]**

| Line of the draw | Selection | Stratum | Gene | Contig | Intron start | Intron end | Line under `gapless_1` | Line under `aligned_5_and_boundary_aligned` |
|---|---|---|---|---|---:|---:|---|---|
| 842 | `draw` | `boundary` | `CG40196` | `NT_033778.4` | 1,516,662 | 1,521,331 | no line | no line |
| 669 | `singleton` | `joint` | `CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | yes | no line |
| 480 | `targeted` | `boundary` | `CG2033` | `NC_004354.4` | 13,337,540 | 13,337,602 | no line | no line |
| 533 | `targeted` | `boundary` | `CG3019` | `NC_004354.4` | 1,033,408 | 1,040,986 | no line | no line |

The lines that there are, each pair of rules apart (`short/aligned.run013.lost.tsv`): **[ran]**

| Line of the draw | Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 669 | `gapless_1` to `gapless_3` | 161 | 160 | 1 | yes | 1 | `left` | `D` | 9 | 2 | 1 | 1 | 0 | 0 | 1 of 1 | 1.0000 | `90_or_more` |
| 669 | `gapless_1` to `gapless_5` | 161 | 0 | 161 | no | 3 | `left` | `D` | 21 | 3 | 1 | 160 | 0 | 1 | 160 of 161 | 0.9938 | `90_or_more` |

**The sites of run report 014** (`docs/dev/run-reports/014/short/inspect.sites.tsv`), as run 014 named them `drawn`, `candidate`, and `context`: the lines that there are, each pair of rules apart. **No form is named as the copied one,** and a break names no boundary. The table: **[ran]**

| Line of the draw | Gene | Relation in run 014 | Site start | Site end | Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `gapless_1` to `gapless_3` | 56 | 56 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `gapless_1` to `gapless_5` | 56 | 56 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `aligned_5_and_boundary_aligned` to `gapless_5` | 56 | 56 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `gapless_1` to `gapless_3` | 59 | 59 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `gapless_1` to `gapless_5` | 59 | 59 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `aligned_5_and_boundary_aligned` to `gapless_5` | 59 | 59 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,610 | `aligned_5_and_boundary_aligned` to `gapless_5` | 38 | 0 | 38 | no | 2 | `junction` | `I` | 4 | 0 | 1 | 37 | 0 | 1 | 37 of 38 | 0.9737 | `90_or_more` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `gapless_1` to `gapless_3` | 46 | 46 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `gapless_1` to `gapless_5` | 46 | 46 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `aligned_5_and_boundary_aligned` to `gapless_5` | 46 | 46 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |

**No line:** the `drawn` site of `CG40196` from 1,516,662 to 1,521,331 under `gapless_1`; the `drawn` site of `CG40196` from 1,516,662 to 1,521,331 under `aligned_5_and_boundary_aligned`; the `drawn` site of `CG2033` from 13,337,540 to 13,337,602 under `gapless_1`; the `drawn` site of `CG2033` from 13,337,540 to 13,337,602 under `aligned_5_and_boundary_aligned`; the `candidate` site of `CG2033` from 13,337,540 to 13,337,610 under `gapless_1`; the `drawn` site of `CG3019` from 1,033,408 to 1,040,986 under `gapless_1`; the `drawn` site of `CG3019` from 1,033,408 to 1,040,986 under `aligned_5_and_boundary_aligned`. The rule to start from does not call that site, so it has no line, and no zero is written for it. **[ran]**


## 9. Step C: resources

Wall time and maximum resident set size of each command, each under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | `aligned_at_junction.py compare --lost`, part L | 23.79 | 1,851,824 | 1.77 | 0 | `provenance/time/A.compare.time` |
| A | `lost_adds_up.py`, part L | 0.14 | 21,280 | 0.02 | 0 | `provenance/time/A.adds_up.time` |
| B | `aligned_at_junction.py compare --lost`, part S | 6.48 | 401,100 | 0.38 | 0 | `provenance/time/B.compare.time` |
| B | `lost_adds_up.py`, part S | 0.17 | 18,144 | 0.02 | 0 | `provenance/time/B.adds_up.time` |

By step, the two commands of a step one after the other: **[ran]**

| Step | Wall time, seconds | Peak memory, GiB |
|---|---:|---:|
| A | 23.9 | 1.77 |
| B | 6.7 | 0.38 |

The tables of the two steps that the specification asks for. A table of breaks goes into the folder if it is under 5 MB (taken here as 5,000,000 bytes): **[ran]**

| Table | Bytes | Lines |  |
|---|---:|---:|---|
| `long/aligned.lost.tsv` | 115,137 | 923 | in the folder |
| `long/aligned.lost_breaks.tsv` | 172,353 | 2,052 | in the folder |
| `long/aligned.summary.json` | 11,048 | 370 | in the folder |
| `short/aligned.run013.lost.tsv` | 62,819 | 520 | in the folder |
| `short/aligned.run013.lost_breaks.tsv` | 13,119 | 148 | in the folder |
| `short/aligned.run013.summary.json` | 10,912 | 370 | in the folder |


## 10. Known limits

- **[read]** No truth. A break that every lost molecule of an intron shares is not thereby explained. (the specification)
- **[read]** A break is read from an alignment. Where the aligner could have placed a gap at more than one place, the table has the place that it chose. (the specification)
- **[read]** The breaks of a molecule are those of its rows that count and pass the rule to start from. A row that the genome stage leaves out, or that fails the rule to start from, adds none. (the specification)
- **[read]** A row with a gap on each side within K bases has two breaks, and so does a molecule with one on each mate. The top break is one of them, and `tied` says when another has as many molecules. (the specification)
- **[read]** The K are those of run 015. The window of the evidence stage stays at ten bases, so an alignment that ends within ten bases of a junction has no row. (the specification)
- **[read]** Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did. (the specification)
- **[read]** The cut-offs of 90% and 50% are a way to count and define no kind of intron. (the specification)
- **[inferred]** The sentences of this report on top breaks are made by a script from the two tables. They tally sides, kinds, lengths, and runs, and say nothing on why a break is there.

## 11. Files

In `docs/dev/run-reports/016/`: **[ran]**

| Path | What it is |
|---|---|
| `016-report.md` | This report |
| `long/aligned.lost.tsv`, `long/aligned.lost_breaks.tsv`, `long/aligned.summary.json` | Step A, part L |
| `short/aligned.run013.lost.tsv`, `short/aligned.run013.lost_breaks.tsv`, `short/aligned.run013.summary.json` | Step B, part S |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of any table of the two steps that the specification asks for and that is not in the folder |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, the sizes and checksums of every file that a step wrote, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package list of the environment |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

No BAM or SAM file and no records table is in the folder, and no table of it has a read name. The nine tables of each step that are those of run 015 are not put in again: they are in `docs/dev/run-reports/015/`, and their sizes and checksums as this run wrote them are in `provenance/run-logs/sizes_and_lines.A.tsv` and `.B.tsv`. **[ran]**

The tables that the specification asks for and that stay on scratch are 0 files, 0 bytes. Each of the two tables of breaks is under 5 MB and is in the folder whole, so `left-on-cluster.tsv` has its header and no other line: **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
