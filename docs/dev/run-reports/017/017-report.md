# Run report 017: the lost molecules, once each

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 12 December 2026. Corrected on 13 December 2026 (section 6, point 10)
Specification: `docs/dev/run-specs/017-the-lost-molecules-once-each.md`

**All of it ran: step A (part L, the long reads, with the groups and the draw) and step B (part S, the pairs of ISO1 on the rows of run 013).** The inputs were verified first, and no step stopped. `shared_adds_up.py` ran twice and stopped in neither. **[ran]**

**This run measures no accuracy, changes no call, and chooses no rule.** It aligned nothing, read no sequence, and read the records that run 015 wrote. Nobody knows where these reads came from. **[read]** (the specification)

**A count of distinct molecules cannot by itself establish independent loci, or accuracy.** A set that two introns share has more than one possible cause: a read that aligns to the transcripts of several genes that are alike, one read with rows at two introns of one gene, and two genes with one interval. The run tells none of them from another, and this report says of no gene that it is a copy of another. **[read]** (the specification)

**No gene was looked up, no sequence was looked at, and no read of Tan et al. was touched** (section 3). **[ran]**

**Each pair of rules is counted apart, and each sample apart.** The four pairs are never added, and neither are the two samples, which are two technologies and are not compared with each other. A number that adds over introns is of **molecules at an intron**, and the size of a union is of **molecules**. **[read]** (the specification)

Commit: `fe838ca58e52367ce09b226bf13b6859a6e10b8d` on `dev`, the merge of pull request 64, in a new clone. It contains the specification, `docs/dev/benchmarks/shared_loss.py`, and run report 016 as pull request 62 merged it (`c4ee48c`). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

The words of the tables, as the script of the checkout defines them. For a pair of rules, the **loss set** of an intron that the first rule calls is the set of molecules that count there under the first rule and not under the second. An intron that the first rule does not call has no loss set and no line. An intron **loses the call** when the second rule does not call it. A gene **loses its last call** when it is called under the first rule and not under the second. Two introns have **the same set** when each has every lost molecule of the other, and a **component** is every intron that is joined to another by an overlap, directly or through others. An intron is a gene and an interval, so two genes with one interval are two introns. **[read]** (`docs/dev/benchmarks/shared_loss.py`)

## 1. Anything surprising, and the results in short

**Nothing stopped, and every number that the specification says is known beforehand holds,** in steps A and B. `shared_adds_up.py` ran twice and printed 209 lines on standard output: 59 begin with `holds` and 150 with `counted`. On standard error it printed `every check holds` each time, and nothing else. No records table was made again. **[ran]**

**One of the 13 initial choices of the draw does not stand.** The specification says that with no molecule shared the script takes exactly those 13. With the loss sets of this run it takes 12 of them: `lower_share` rank 6 (`CG9580`) was passed over for shared molecules, since 12 of its 13 lost molecules are lost molecules of a line taken before it, and the reserve of rank 7 of that stratum (`CG5887`) is taken in its place. No stratum stayed short, and no two lines that are taken share a lost molecule (section 7, the draw). The sample stays provisional until the review agent has checked both tables of the draw. **[ran]**

**What was not known beforehand: the lost molecules, once each.** A count of distinct molecules cannot by itself establish independent loci, or accuracy, and a set that two introns share has more than one possible cause, of which this run tells none from another. **[read]** (the specification)

**The molecules at an intron and the molecules, and the genes that lose their last call** (`long/shared.shared.tsv` and `short/shared.run013.shared.tsv`). The pairs of rules are never added, and neither are the two samples: **[ran]**

| Sample | Pair of rules | Molecules at an intron lost | Molecules lost | Lost at more than one intron | Lost in more than one gene | Genes that lose their last call | Of those, share a lost molecule with another such gene |
|---|---|---:|---:|---:|---:|---:|---:|
| the long reads | `as_now` to `gapless_5` | 24,008 | 15,173 | 3,700 | 808 | 94 | 40 |
| the long reads | `gapless_1` to `gapless_3` | 9,301 | 7,398 | 682 | 323 | 62 | 35 |
| the long reads | `gapless_1` to `gapless_5` | 14,695 | 10,536 | 1,756 | 488 | 75 | 38 |
| the long reads | `aligned_5_and_boundary_aligned` to `gapless_5` | 14,028 | 10,611 | 1,616 | 489 | 75 | 38 |
| the pairs of ISO1, rows of run 013 | `as_now` to `gapless_5` | 13,749 | 12,701 | 904 | 111 | 10 | 0 |
| the pairs of ISO1, rows of run 013 | `gapless_1` to `gapless_3` | 8,616 | 8,559 | 57 | 56 | 3 | 0 |
| the pairs of ISO1, rows of run 013 | `gapless_1` to `gapless_5` | 9,477 | 9,373 | 104 | 56 | 6 | 0 |
| the pairs of ISO1, rows of run 013 | `aligned_5_and_boundary_aligned` to `gapless_5` | 9,208 | 9,152 | 56 | 55 | 7 | 0 |

**The four groups of run 016, on the long reads** (`long/shared.shared_groups.tsv`; section 7 has the other three pairs of rules): **[ran]**

- **`left_insertion_of_3_after_2`,** `gapless_1` to `gapless_5`: its 21 introns (21 distinct intervals) have 8 distinct loss sets that overlap, every two of them, by 29 to 61 molecules. 14 of the introns have one set. The 1,220 molecules at an intron are 61 molecules, and no molecule is in all of the sets. **[ran]**
- **`same_summary_of_14`,** `gapless_1` to `gapless_5`: its 14 introns (14 distinct intervals) have one loss set: the 854 molecules at an intron are 61 molecules, each lost at every one of them. **[ran]**
- **`same_summary_of_5`,** `gapless_1` to `gapless_5`: its 5 introns (5 distinct intervals) have one loss set: the 155 molecules at an intron are 31 molecules, each lost at every one of them. **[ran]**
- **`same_summary_of_2`,** `gapless_1` to `gapless_5`: its 2 introns (1 distinct interval) have one loss set: the 112 molecules at an intron are 56 molecules, each lost at every one of them. **[ran]**

**On the pairs, few molecules are lost at more than one intron.** From `gapless_1` to `gapless_5` the 9,477 molecules at an intron are 9,373 molecules, and `Dmel_CR45851` loses 7,340 of them, 7,284 at that intron alone. No gene that loses its last call on the pairs shares a lost molecule with another gene that loses its last call, under any of the four pairs of rules. **[ran]**


## 2. Code, tools, and environment

- Commit `fe838ca58e52367ce09b226bf13b6859a6e10b8d` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run017/RetroDetector`, which was the head of `dev` when it was cloned. `git log` of the clone has the merges of pull requests 62 (`c4ee48c`, run report 016), 63 (`ec5788d`), and 64 (`fe838ca`, this specification). **[ran]**
- The checkout was clean before and after: `git status --porcelain` printed nothing in the setup job and after each of the three jobs, and no ignored file was in it either (`provenance/environment/versions.txt`, and the `*.checkout-status.*` and `*.checkout-ignored.*` files of `provenance/run-logs/`, which are empty). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16. samtools is not needed and was not installed. The package `retrodetector` is not installed: the scripts read what they need from the checkout. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job. The commands of the specification ran as `python`, without `-I`, so the second setting held and nothing was written into the checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit of C: fe838ca58e52367ce09b226bf13b6859a6e10b8d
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


## 3. No gene was looked up, no sequence was looked at, and no read of Tan et al. was touched

- **[ran]** **No gene was looked up.** I searched for no gene anywhere: not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web. Nothing was compared with the panel of Bai et al., and I did not open `docs/dev/truth-sets/bai-panel-curation/`. A gene in this report is the name that a table of this run gives it.
- **[ran]** **No sequence was looked at.** The two commands read the records tables and the rows. The script that checks the folder reads the read names of the two records tables, to see that none is in the folder, and uses no other column. I looked at no row of those tables myself, at no read, and at no site of the draw. The sample stays provisional until the review agent has checked both tables of the draw.
- **[ran]** **No read of Tan et al. was touched.** No job and no command of mine in this run read a file of run 008 or anything under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The paths that the jobs read are those of section 5 and the checkout, and the job scripts name no other.
- **[ran]** **Nothing was aligned, and no records table was made again.** The two steps read the two records tables that run 015 left on scratch, after their checksums were verified.
- **[ran]** **No setting was chosen from a table of this run.** The pairs of rules, the groups, and the draw are those of the specification, and every command ran once.
- **[ran]** **No table of this run has a read name, and no read name is in this report or its folder.** The sets of molecules stayed in the memory of the script. The script that put the folder together checks that no table has a column of read names and that no read name of the two records tables is anywhere in the folder (section 6, point 6).

## 4. Commands, Slurm scripts, and jobs

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). One core for each job, as the specification says is enough: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41748024 | `rd017_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 1 | 8G | 2026-12-12T21:04:54 | 00:02:31 | COMPLETED, 0:0 | 2200172K | `g-c-1-4-02` |
| 41748025 | `rd017_checks` | `provenance/scripts/checks.sbatch`: the inputs are verified | 1 | 8G | 2026-12-12T21:07:34 | 00:00:05 | COMPLETED, 0:0 | 261852K | `g-c-1-6-27` |
| 41748026 | `rd017_step_A` | `provenance/scripts/step_A.sbatch`: step A, part L | 1 | 16G | 2026-12-12T21:07:49 | 00:00:18 | COMPLETED, 0:0 | 2044432K | `g-c-1-4-16` |
| 41748027 | `rd017_step_B` | `provenance/scripts/step_B.sbatch`: step B, part S | 1 | 16G | 2026-12-12T21:07:49 | 00:00:09 | COMPLETED, 0:0 | 404736K | `g-c-1-6-26` |


`MaxRSS` of `sacct` is that of the whole batch step, and holds the file cache of the job where a job takes checksums of large files. The memory of a command is the number of `/usr/bin/time` in section 9. **[inferred]**

The job ids (`provenance/jobids.txt`): **[ran]**

```
setup=41748024
checks=41748025 (the inputs are verified)
step_A=41748026
step_B=41748027
```


How the jobs were submitted, from the login node. Steps A and B waited for the job of the checks: **[ran]**

```sh
S0=$(sbatch --parsable hpc/scripts/setup.sbatch)
K0=$(sbatch --parsable --dependency=afterok:$S0 --kill-on-invalid-dep=yes hpc/scripts/checks.sbatch)
SA=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/step_A.sbatch)
SB=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/step_B.sbatch)
```

Every job script reads `provenance/scripts/common.sh` first, which sets `C`, the names of the inputs, and the `PATH`, and goes to the run directory `/scratch/rranallo-benavidez/retrodetector-work/run017/work`, which was new. Then come the lines with which the specification says every job script starts: **[ran]**

```sh
# Run specification 017: settings and helpers shared by the job scripts. Sourced before the lines that the
# specification asks for, since those lines need C. Written by the HPC agent. Nothing here changes an option of
# a script of the checkout.
R=/scratch/rranallo-benavidez/retrodetector-work/run017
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
#SBATCH --job-name=rd017_checks
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.err
# Run specification 017: the inputs are verified before anything else. This job reads the inputs and
# writes logs/. It runs no step and makes no table. A report that does not hold, a draw that is not
# the one of the specification, or a file of part L that is gone or differs, ends the job, and no
# other job starts. A file of part S that is gone or
# differs is written into logs/part_S.inputs.txt, the job goes on, step B is left out, and step A runs.
source /scratch/rranallo-benavidez/retrodetector-work/run017/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/017
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
REP16=$C/docs/dev/run-reports/016
PAIRS="as_now:gapless_5 gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
# ---- end of the lines of the specification
begin checks
REP=$C/docs/dev/run-reports
L_SUM=d1d3973e332725a00687663a02f9799ba6d85d533f0ac1ff485e60f21289e5d6   # long/records.tsv, as the specification gives it
S_SUM=acb0e767db54d69a2a4799e50a2cb0d23e07dbaf7967266a6db2e854b87df41e   # short/records.tsv
R13_SUM=0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b # ROWS13
DRAW_SUM=14c6f3f1d0729a8012c3c3f8bd09d9126cbb0cd57df0ae93f043ee611993b2b5 # provisional_draw.tsv

expect() {  # manifest (path bytes lines sha256), path: the SHA-256 line for sha256sum -c
    awk -F '\t' -v path="$2" '$1 == path {print $4 "  " path}' $1
}
lines_of() {  # manifest (path bytes lines sha256), path: the line count that the manifest gives
    awk -F '\t' -v path="$2" '$1 == path {print $3}' $1
}

# the reports of runs 009, 013, 015, and 016 in the checkout, each against its own files.sha256
: > logs/check.reports.txt
for n in 009 013 015 016; do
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
  sha256sum $B/shared_loss.py $B/aligned_at_junction.py $S/shared_adds_up.py $S/groups_of_run_016.py $S/groups.tsv $S/provisional_draw.tsv
  wc -l $S/groups.tsv $S/provisional_draw.tsv; } | tee logs/check.checkout.txt
# the draw of the review agent, against the checksum of the specification
echo "$DRAW_SUM  $S/provisional_draw.tsv" > logs/draw.expected.sha256
sha256sum -c logs/draw.expected.sha256 | tee logs/check.draw.txt
if [ "$(grep -c ': OK$' logs/check.draw.txt)" -ne 1 ]; then
    echo "provisional_draw.tsv is not the file of the specification" >&2
    exit 1
fi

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
#SBATCH --job-name=rd017_step_A
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.err
# Run specification 017, step A: part L, the lost molecules of the long reads once each, the groups, and the draw.
# The commands are those of the specification. Added by the HPC agent, and nothing else: common.sh,
# /usr/bin/time -v around each python command, the standard output and standard error of each kept
# in logs/ and printed, and the sizes of the files that the step wrote.
source /scratch/rranallo-benavidez/retrodetector-work/run017/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/017
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
REP16=$C/docs/dev/run-reports/016
PAIRS="as_now:gapless_5 gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
# ---- end of the lines of the specification
begin step_A

echo "===== step A starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/A.shared.time \
python $B/shared_loss.py --records $W15/long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --gapless 1 3 5 --pairs $PAIRS --groups $S/groups.tsv \
    --draw $S/provisional_draw.tsv --out long/shared > logs/A.shared.out.txt 2> logs/A.shared.txt || code=$?
said $code logs/A.shared.out.txt logs/A.shared.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long/shared.*; } | tee logs/sizes_and_lines.A.tsv
set -x
code=0
/usr/bin/time -v -o logs/A.adds_up.time \
python $S/shared_adds_up.py --now long/shared --before $REP15/long/aligned \
    --lost $REP16/long/aligned.lost.tsv --pairs $PAIRS --groups $S/groups.tsv \
    --draw $S/provisional_draw.tsv > logs/A.adds_up.out.txt 2> logs/A.adds_up.txt || code=$?
said $code logs/A.adds_up.out.txt logs/A.adds_up.txt
echo "step A: $SECONDS seconds" | tee logs/step_A.seconds.$JOB.txt
finish step_A
```


`provenance/scripts/step_B.sbatch`, step B: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd017_step_B
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run017/hpc/slurm/%x-%j.err
# Run specification 017, step B: part S, the same on the pairs of ISO1, rows of run 013. The commands
# are those of the specification. Added by the HPC agent, and nothing else: common.sh, the line that
# ends the job when the job of the checks did not find the two files of part S as their reports give
# them, /usr/bin/time -v around each python command, the standard output and standard error of each
# kept in logs/ and printed, and the sizes of the files that the step wrote.
source /scratch/rranallo-benavidez/retrodetector-work/run017/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/017
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
REP16=$C/docs/dev/run-reports/016
PAIRS="as_now:gapless_5 gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
# ---- end of the lines of the specification
begin step_B
if [ "$(cat logs/part_S.inputs.txt 2> /dev/null)" != "ok" ]; then
    echo "step B is left out: $(cat logs/part_S.inputs.txt 2> /dev/null || echo 'the job of the checks wrote no result')" | tee logs/B.left_out.txt >&2
    exit 1
fi

echo "===== step B starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/B.shared.time \
python $B/shared_loss.py --records $W15/short/records.tsv --rows $ROWS13 \
    --introns $REP13/genome/iso1/iso1.genome_intron_support.tsv \
    --gapless 1 3 5 --pairs $PAIRS --out short/shared.run013 > logs/B.shared.out.txt 2> logs/B.shared.txt || code=$?
said $code logs/B.shared.out.txt logs/B.shared.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/shared.run013.*; } | tee logs/sizes_and_lines.B.tsv
set -x
code=0
/usr/bin/time -v -o logs/B.adds_up.time \
python $S/shared_adds_up.py --now short/shared.run013 \
    --before $REP15/short/aligned.run013 \
    --lost $REP16/short/aligned.run013.lost.tsv --pairs $PAIRS > logs/B.adds_up.out.txt 2> logs/B.adds_up.txt || code=$?
said $code logs/B.adds_up.out.txt logs/B.adds_up.txt
echo "step B: $SECONDS seconds" | tee logs/step_B.seconds.$JOB.txt
finish step_B
```


## 5. The inputs, verified first

All checks ran in a job of their own, before anything else. Steps A and B started only after it had ended without an error. A report that did not hold, a draw that was not the file of the specification, or a file of part L that was gone or differed, would have ended that job, and nothing else would have run. A file of part S that was gone or differed would have been written down, step B would have ended at its first line, and step A would have run. **[ran]**

Each report against its own `files.sha256` (`provenance/run-logs/check.reports.txt`, and one file for each report beside it): **[ran]**

```
report 009: 121 files listed, 121 hold
report 013: 146 files listed, 146 hold
report 015: 180 files listed, 180 hold
report 016: 88 files listed, 88 hold
```

The checkout: its commit, the number of changed files, and the checksums and line counts of the scripts, the groups, and the draw (`provenance/run-logs/check.checkout.txt`): **[ran]**

```
fe838ca58e52367ce09b226bf13b6859a6e10b8d
0
488ad06c7445434ebe108ccdad392dde88d5976e018d3a5afb19ca9ad7ed5475  $C/docs/dev/benchmarks/shared_loss.py
03f7bebab0d78ef509952e2a0fd6ff60115b51f90b3f480ed22181270ba68202  $C/docs/dev/benchmarks/aligned_at_junction.py
90ba4befab0e2ad9e54b7ddabcb46ba200977034dcc87247263e1a4256067d64  $C/docs/dev/run-specs/017/shared_adds_up.py
273e58e300e3dfc65e2a64de4503120b59dcd9b5edd0d443da2160d68782b753  $C/docs/dev/run-specs/017/groups_of_run_016.py
5123672e11df226e5ad8f82b2a75589d1804a3dcd3391547fee76a511c9b174d  $C/docs/dev/run-specs/017/groups.tsv
14c6f3f1d0729a8012c3c3f8bd09d9126cbb0cd57df0ae93f043ee611993b2b5  $C/docs/dev/run-specs/017/provisional_draw.tsv
   43 $C/docs/dev/run-specs/017/groups.tsv
   94 $C/docs/dev/run-specs/017/provisional_draw.tsv
  137 total
```

**The draw of the review agent,** against the SHA-256 that the specification gives, `14c6f3f1d0729a8012c3c3f8bd09d9126cbb0cd57df0ae93f043ee611993b2b5` (`provenance/run-logs/check.draw.txt`): **[ran]**

```
$C/docs/dev/run-specs/017/provisional_draw.tsv: OK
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

The result of the check of part S is `ok` (`provenance/run-logs/part_S.inputs.txt`). The checksums that the manifests give for the two records tables and for `ROWS13` are those that the specification gives. **[ran]**


No input was missing, and none differs. The rows of run 009 on scratch are purged on or after Friday 15 January 2027, as the specification says. This run ran on 12 December 2026, before that. **[read]** (the specification, and the date of the jobs)

## 6. Deviations from the specification, and additions

1. **[ran]** **Four jobs.** The setup, the checks of the inputs, step A, and step B, each with one core. Steps A and B ran at the same time after the checks: they read different inputs and write files of different names.
2. **[ran]** **`/usr/bin/time -v` is around each `python` command.**
3. **[ran]** **The standard output and standard error of each `python` command are kept in files of `logs/` and printed.** The `|| code=$?` after a command is for that: the job prints the files and then ends with the status of the command if it is not 0. None was.
4. **[ran]** **What the job of the checks would have done with a draw that differs.** The specification says to verify `provisional_draw.tsv` against its checksum before anything else, and not what to do if it differs. The job would have ended there, and no step would have run. The draw is the file of the specification, so this did not come up.
5. **[ran]** **This document lists no gene that loses its last call,** as the specification asks, and gives a line for every component of three introns or more. The lines of the components of two introns, of the pairs of introns, and of the genes are in the tables of the folder, which are whole.
6. **[ran]** **Checks of the folder, as additions.** The script that puts the folder together refuses a BAM or SAM file and a records table. It refuses any table with a column `read_name`, any read name of the two records tables of run 015 anywhere in the folder, and any stretch of twenty or more letters of `A`, `C`, `G`, `T`, and `N`. It stops if the two steps wrote any table but the ten and the six of the specification. It refuses a statement of this document without a label.
7. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The checkout, the environment, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run017/`, as in the runs before. Everything that a step wrote is under `work/`.
8. **[ran]** **What I read outside the directories of rule 5.** To write the job scripts and the scripts of this report I read my own scripts of run 016 (its `hpc/` folder, which is no work directory).
9. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.
10. **[ran]** **Correction of 13 December 2026, after the review of pull request 66.** The part of section 7 on the draw opened with "The draw of the review agent, applied to the loss sets of `gapless_1` to `gapless_5`". That was wrong for the six lines of the stratum `junction`, two of which are taken: their rows of `long/shared.draw.tsv` start at `aligned_5_and_boundary_aligned`. The mistake was mine, in `provenance/scripts/report_tables.py`, which wrote one pair of rules there for all lines. The script now reads the rules of a line from its own row. The sentence is replaced by the one that the review gave, and `from` and `to`, with the molecules under each of the two rules, are shown with every line of the draw that this document displays. Changed by this correction: `017-report.md`, `provenance/report/tables/L_draw.md`, `provenance/report/017-report.template.md`, `provenance/scripts/report_tables.py`, and `files.sha256`. **Nothing was run again.** The ten tables of `long/` and the six of `short/` are byte for byte as they were, and so are the job scripts, the logs of the jobs, the time records, and the Slurm files.

## 7. Step A, part L: the lost molecules of the long reads, the groups, and the draw

### What the commands printed

`shared_loss.py` printed, on standard output (`provenance/run-logs/A.shared.out.txt`, which is empty): **[ran]**

and on standard error (`provenance/run-logs/A.shared.txt`): **[ran]**

```
as_now to gapless_5: 15173 molecules lost at 351 introns that are called
gapless_1 to gapless_3: 7398 molecules lost at 307 introns that are called
gapless_1 to gapless_5: 10536 molecules lost at 307 introns that are called
aligned_5_and_boundary_aligned to gapless_5: 10611 molecules lost at 308 introns that are called
```

**Every line that `shared_adds_up.py` printed,** on standard output (`provenance/run-logs/A.adds_up.out.txt`): **[ran]**

```
holds: as_now to gapless_5: 351 introns called under as_now, with their support
holds: as_now to gapless_5: 517 pairs of introns that share a lost molecule
holds: as_now to gapless_5: 14 same sets and 45 components, by the pairs
holds: as_now to gapless_5: 15173 molecules lost, which add up to the loss sets
holds: as_now to gapless_5: 219 genes called, 94 lose their last call
holds: as_now to gapless_5: the 28 counts of .shared.tsv
holds: as_now to gapless_5: 4 groups, by the lines of their introns and pairs
holds: gapless_1 to gapless_3: 307 introns called under gapless_1, with their support
holds: gapless_1 to gapless_3: the molecules lost at each are those of --lost
holds: gapless_1 to gapless_3: 292 pairs of introns that share a lost molecule
holds: gapless_1 to gapless_3: 5 same sets and 27 components, by the pairs
holds: gapless_1 to gapless_3: 7398 molecules lost, which add up to the loss sets
holds: gapless_1 to gapless_3: 200 genes called, 62 lose their last call
holds: gapless_1 to gapless_3: the 28 counts of .shared.tsv
holds: gapless_1 to gapless_3: 4 groups, by the lines of their introns and pairs
holds: gapless_1 to gapless_5: 307 introns called under gapless_1, with their support
holds: gapless_1 to gapless_5: the molecules lost at each are those of --lost
holds: gapless_1 to gapless_5: 383 pairs of introns that share a lost molecule
holds: gapless_1 to gapless_5: 7 same sets and 36 components, by the pairs
holds: gapless_1 to gapless_5: 10536 molecules lost, which add up to the loss sets
holds: gapless_1 to gapless_5: 200 genes called, 75 lose their last call
holds: gapless_1 to gapless_5: the 28 counts of .shared.tsv
holds: gapless_1 to gapless_5: 4 groups, by the lines of their introns and pairs
holds: aligned_5_and_boundary_aligned to gapless_5: 308 introns called under aligned_5_and_boundary_aligned, with their support
holds: aligned_5_and_boundary_aligned to gapless_5: the molecules lost at each are those of --lost
holds: aligned_5_and_boundary_aligned to gapless_5: 395 pairs of introns that share a lost molecule
holds: aligned_5_and_boundary_aligned to gapless_5: 7 same sets and 38 components, by the pairs
holds: aligned_5_and_boundary_aligned to gapless_5: 10611 molecules lost, which add up to the loss sets
holds: aligned_5_and_boundary_aligned to gapless_5: 200 genes called, 75 lose their last call
holds: aligned_5_and_boundary_aligned to gapless_5: the 28 counts of .shared.tsv
holds: aligned_5_and_boundary_aligned to gapless_5: 4 groups, by the lines of their introns and pairs
counted: the draw: cluster: 1 taken
counted: the draw: insertion: 3 taken
counted: the draw: deletion: 3 taken
counted: the draw: junction: 2 taken
counted: the draw: lower_share: 2 taken
counted: the draw: retained: 2 taken
holds: the draw: 93 lines as drawn, 13 taken by its rule, 0 of them with molecules shared with a line taken before
counted: as_now to gapless_5: introns_called_from: 351
counted: as_now to gapless_5: introns_losing_the_call: 144
counted: as_now to gapless_5: molecule_introns_lost: 24008
counted: as_now to gapless_5: molecules_lost: 15173
counted: as_now to gapless_5: molecules_lost_at_more_introns: 3700
counted: as_now to gapless_5: molecules_lost_in_more_genes: 808
counted: as_now to gapless_5: overlapping_pairs: 517
counted: as_now to gapless_5: same_sets: 14
counted: as_now to gapless_5: introns_in_same_sets: 44
counted: as_now to gapless_5: components: 45
counted: as_now to gapless_5: introns_in_components: 191
counted: as_now to gapless_5: genes_called_from: 219
counted: as_now to gapless_5: genes_losing_the_last_call: 94
counted: as_now to gapless_5: losing_genes_sharing_with_a_losing_gene: 40
counted: as_now to gapless_5: losing_genes_sharing_with_a_gene: 44
counted: as_now to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 5
counted: as_now to gapless_5: losing_genes_with_support_left: 26
counted: gapless_1 to gapless_3: introns_called_from: 307
counted: gapless_1 to gapless_3: introns_losing_the_call: 78
counted: gapless_1 to gapless_3: molecule_introns_lost: 9301
counted: gapless_1 to gapless_3: molecules_lost: 7398
counted: gapless_1 to gapless_3: molecules_lost_at_more_introns: 682
counted: gapless_1 to gapless_3: molecules_lost_in_more_genes: 323
counted: gapless_1 to gapless_3: overlapping_pairs: 292
counted: gapless_1 to gapless_3: same_sets: 5
counted: gapless_1 to gapless_3: introns_in_same_sets: 26
counted: gapless_1 to gapless_3: components: 27
counted: gapless_1 to gapless_3: introns_in_components: 100
counted: gapless_1 to gapless_3: genes_called_from: 200
counted: gapless_1 to gapless_3: genes_losing_the_last_call: 62
counted: gapless_1 to gapless_3: losing_genes_sharing_with_a_losing_gene: 35
counted: gapless_1 to gapless_3: losing_genes_sharing_with_a_gene: 35
counted: gapless_1 to gapless_3: losing_genes_with_a_lost_molecule_kept_in_the_gene: 2
counted: gapless_1 to gapless_3: losing_genes_with_support_left: 18
counted: gapless_1 to gapless_5: introns_called_from: 307
counted: gapless_1 to gapless_5: introns_losing_the_call: 100
counted: gapless_1 to gapless_5: molecule_introns_lost: 14695
counted: gapless_1 to gapless_5: molecules_lost: 10536
counted: gapless_1 to gapless_5: molecules_lost_at_more_introns: 1756
counted: gapless_1 to gapless_5: molecules_lost_in_more_genes: 488
counted: gapless_1 to gapless_5: overlapping_pairs: 383
counted: gapless_1 to gapless_5: same_sets: 7
counted: gapless_1 to gapless_5: introns_in_same_sets: 31
counted: gapless_1 to gapless_5: components: 36
counted: gapless_1 to gapless_5: introns_in_components: 147
counted: gapless_1 to gapless_5: genes_called_from: 200
counted: gapless_1 to gapless_5: genes_losing_the_last_call: 75
counted: gapless_1 to gapless_5: losing_genes_sharing_with_a_losing_gene: 38
counted: gapless_1 to gapless_5: losing_genes_sharing_with_a_gene: 40
counted: gapless_1 to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 2
counted: gapless_1 to gapless_5: losing_genes_with_support_left: 23
counted: aligned_5_and_boundary_aligned to gapless_5: introns_called_from: 308
counted: aligned_5_and_boundary_aligned to gapless_5: introns_losing_the_call: 101
counted: aligned_5_and_boundary_aligned to gapless_5: molecule_introns_lost: 14028
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost: 10611
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost_at_more_introns: 1616
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost_in_more_genes: 489
counted: aligned_5_and_boundary_aligned to gapless_5: overlapping_pairs: 395
counted: aligned_5_and_boundary_aligned to gapless_5: same_sets: 7
counted: aligned_5_and_boundary_aligned to gapless_5: introns_in_same_sets: 31
counted: aligned_5_and_boundary_aligned to gapless_5: components: 38
counted: aligned_5_and_boundary_aligned to gapless_5: introns_in_components: 154
counted: aligned_5_and_boundary_aligned to gapless_5: genes_called_from: 200
counted: aligned_5_and_boundary_aligned to gapless_5: genes_losing_the_last_call: 75
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_sharing_with_a_losing_gene: 38
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_sharing_with_a_gene: 41
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 2
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_with_support_left: 22
counted: genes that lose their last call to gapless_5, from as_now and from gapless_1: 75 from both, 94 from one or the other
counted: genes that lose their last call to gapless_5, from as_now and from aligned_5_and_boundary_aligned: 75 from both, 94 from one or the other
counted: genes that lose their last call to gapless_5, from gapless_1 and from aligned_5_and_boundary_aligned: 69 from both, 81 from one or the other
counted: genes that lose their last call to gapless_5 from as_now, and from none of gapless_1 and aligned_5_and_boundary_aligned: 13
```

and on standard error (`provenance/run-logs/A.adds_up.txt`): **[ran]**

```
every check holds
```


**The lines that begin with `counted:` are above. Beside the table of the specification** (the counts of this run are those of `long/shared.shared.tsv`): **[ran]**

| Pair of rules |  | Introns called under the first | Lose the call | Molecules at an intron lost | At introns that lose the call | At introns that keep it | Genes called under the first | Genes that lose their last call | Of those, with support left under the second rule |  |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `as_now` to `gapless_5` | the specification | 351 | 144 | 24,008 | 18,247 | 5,761 | 219 | 94 | 26 |  |
|  | this run | 351 | 144 | 24,008 | 18,247 | 5,761 | 219 | 94 | 26 | holds |
| `gapless_1` to `gapless_3` | the specification | 307 | 78 | 9,301 | 8,002 | 1,299 | 200 | 62 | 18 |  |
|  | this run | 307 | 78 | 9,301 | 8,002 | 1,299 | 200 | 62 | 18 | holds |
| `gapless_1` to `gapless_5` | the specification | 307 | 100 | 14,695 | 11,162 | 3,533 | 200 | 75 | 23 |  |
|  | this run | 307 | 100 | 14,695 | 11,162 | 3,533 | 200 | 75 | 23 | holds |
| `aligned_5_and_boundary_aligned` to `gapless_5` | the specification | 308 | 101 | 14,028 | 11,281 | 2,747 | 200 | 75 | 22 |  |
|  | this run | 308 | 101 | 14,028 | 11,281 | 2,747 | 200 | 75 | 22 | holds |

**The genes that lose their last call to `gapless_5`, by their names** (`long/shared.shared_genes.tsv`): 69 lose it from both `gapless_1` and the nominated condition, 81 from one or the other, and 13 of the 94 from the caller as it is are among neither. The specification says 69, 81, and 13: holds. The lines that the second command prints for them, once: **[ran]**

```
counted: genes that lose their last call to gapless_5, from as_now and from gapless_1: 75 from both, 94 from one or the other
counted: genes that lose their last call to gapless_5, from as_now and from aligned_5_and_boundary_aligned: 75 from both, 94 from one or the other
counted: genes that lose their last call to gapless_5, from gapless_1 and from aligned_5_and_boundary_aligned: 69 from both, 81 from one or the other
counted: genes that lose their last call to gapless_5 from as_now, and from none of gapless_1 and aligned_5_and_boundary_aligned: 13
```


### The molecules at an intron, and the molecules

**The molecules at an intron lost, and the molecules lost** (`long/shared.shared.tsv`). A number of molecules at an intron adds over introns, and a number of molecules is the size of a union. "At both" are the molecules that are lost at an intron that loses the call and at one that keeps it, so the two numbers of molecules add up to the molecules lost with these counted once: **[ran]**

| Pair of rules | Molecules at an intron lost | Molecules lost | At an intron where the call is lost: molecules at an intron | Molecules | Where the call is kept: molecules at an intron | Molecules | Molecules lost at both |
|---|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 24,008 | 15,173 | 18,247 | 13,396 | 5,761 | 2,418 | 641 |
| `gapless_1` to `gapless_3` | 9,301 | 7,398 | 8,002 | 6,294 | 1,299 | 1,188 | 84 |
| `gapless_1` to `gapless_5` | 14,695 | 10,536 | 11,162 | 9,172 | 3,533 | 1,763 | 399 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 14,028 | 10,611 | 11,281 | 9,071 | 2,747 | 1,885 | 345 |

**The lost molecules by where they are lost** (`long/shared.shared_molecules.tsv`), a molecule once. An intron here is one that the first rule calls, and "another intron" in the last two lines is any other intron, called or not: **[ran]**

| Molecules lost | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |
|---|---:|---:|---:|---:|
| all | 15,173 | 7,398 | 10,536 | 10,611 |
| at one intron | 11,473 | 6,716 | 8,780 | 8,995 |
| at two introns | 1,932 | 570 | 987 | 1,135 |
| at three to five introns | 1,365 | 39 | 687 | 404 |
| at six introns or more | 403 | 73 | 82 | 77 |
| in one gene | 14,365 | 7,075 | 10,048 | 10,122 |
| in two genes | 699 | 229 | 382 | 383 |
| in three genes or more | 109 | 94 | 106 | 106 |
| still count under the second rule at another intron | 5,056 | 2,726 | 3,815 | 3,673 |
| of those, at an intron of a gene that they are lost in | 4,580 | 2,478 | 3,472 | 3,316 |


### The same sets and the overlaps

**The same sets and the overlaps** (`long/shared.shared.tsv`, `.shared_introns.tsv`, `.shared_pairs.tsv`, and `.shared_components.tsv`). Two introns have the same set when each has every lost molecule of the other. A component is every intron that is joined to another by an overlap, directly or through others, and a chain of overlaps need not have a molecule in common: the column "in all of them" says whether a component has: **[ran]**

|  | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |
|---|---:|---:|---:|---:|
| Pairs of introns that share a lost molecule | 517 | 292 | 383 | 395 |
| Of them, with the same set | 115 | 106 | 110 | 110 |
| Introns that share a lost molecule with another | 191 | 100 | 147 | 154 |
| Same sets with two introns or more | 14 | 5 | 7 | 7 |
| Introns that they hold | 44 | 26 | 31 | 31 |
| Introns of each same set | 14, 5, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2 | 14, 5, 3, 2, 2 | 14, 5, 3, 3, 2, 2, 2 | 14, 5, 3, 3, 2, 2, 2 |
| Components | 45 | 27 | 36 | 38 |
| Introns in components | 191 | 100 | 147 | 154 |
| Components of three introns or more | 27 | 12 | 22 | 23 |

`as_now` to `gapless_5`: a line for every component of three introns or more, 27 of 45 (`long/shared.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 3 | 0 | 3 | 74 | 44 | 1 | 3 | 1 | 3 | 3 | 1 | 29 |
| 2 | 5 | 5 | 1 | 1 | 4 | 180 | 153 | 0 | 5 | 1 | 10 | 6 | 1 | 10 |
| 3 | 3 | 3 | 3 | 1 | 2 | 163 | 155 | 2 | 3 | 1 | 3 | 3 | 2 | 5 |
| 4 | 10 | 10 | 1 | 2 | 8 | 1,042 | 280 | 0 | 10 | 1 | 45 | 38 | 1 | 261 |
| 6 | 3 | 3 | 2 | 3 | 0 | 415 | 191 | 66 | 3 | 1 | 3 | 3 | 66 | 153 |
| 7 | 3 | 3 | 2 | 1 | 2 | 180 | 176 | 1 | 3 | 1 | 3 | 3 | 1 | 3 |
| 8 | 5 | 5 | 1 | 1 | 4 | 230 | 199 | 0 | 5 | 1 | 10 | 6 | 1 | 14 |
| 9 | 8 | 8 | 1 | 3 | 5 | 752 | 237 | 0 | 7 | 2 | 28 | 20 | 1 | 236 |
| 11 | 4 | 4 | 1 | 2 | 2 | 303 | 180 | 0 | 4 | 1 | 6 | 5 | 2 | 114 |
| 14 | 3 | 3 | 1 | 2 | 1 | 154 | 129 | 8 | 3 | 1 | 3 | 3 | 8 | 16 |
| 15 | 6 | 6 | 6 | 6 | 0 | 173 | 33 | 12 | 2 | 5 | 15 | 15 | 12 | 32 |
| 18 | 5 | 5 | 2 | 3 | 2 | 366 | 182 | 0 | 4 | 2 | 10 | 7 | 3 | 166 |
| 20 | 6 | 6 | 4 | 2 | 4 | 229 | 216 | 0 | 6 | 1 | 15 | 8 | 1 | 5 |
| 22 | 3 | 3 | 1 | 1 | 2 | 187 | 183 | 0 | 3 | 1 | 3 | 2 | 1 | 3 |
| 23 | 5 | 5 | 2 | 4 | 1 | 431 | 165 | 0 | 5 | 1 | 10 | 8 | 1 | 137 |
| 26 | 9 | 9 | 1 | 1 | 8 | 3,558 | 650 | 0 | 9 | 1 | 36 | 36 | 3 | 528 |
| 27 | 3 | 3 | 1 | 2 | 1 | 410 | 168 | 80 | 3 | 1 | 3 | 3 | 80 | 162 |
| 28 | 9 | 9 | 1 | 3 | 6 | 444 | 145 | 0 | 8 | 2 | 36 | 22 | 1 | 141 |
| 29 | 22 | 22 | 22 | 22 | 0 | 2,043 | 823 | 0 | 9 | 14 | 231 | 231 | 29 | 61 |
| 32 | 3 | 3 | 1 | 3 | 0 | 307 | 153 | 66 | 3 | 1 | 3 | 3 | 68 | 78 |
| 33 | 15 | 15 | 5 | 2 | 13 | 797 | 368 | 0 | 11 | 2 | 105 | 47 | 1 | 338 |
| 34 | 5 | 5 | 2 | 4 | 1 | 513 | 201 | 2 | 5 | 1 | 10 | 10 | 2 | 105 |
| 35 | 3 | 3 | 1 | 3 | 0 | 435 | 377 | 25 | 3 | 1 | 3 | 3 | 25 | 31 |
| 37 | 5 | 5 | 2 | 3 | 2 | 601 | 349 | 0 | 5 | 1 | 10 | 7 | 1 | 137 |
| 40 | 3 | 3 | 3 | 0 | 3 | 9 | 3 | 3 | 1 | 3 | 3 | 3 | 3 | 3 |
| 41 | 3 | 3 | 1 | 1 | 2 | 191 | 177 | 0 | 3 | 1 | 3 | 2 | 1 | 13 |
| 43 | 3 | 3 | 1 | 1 | 2 | 233 | 223 | 0 | 3 | 1 | 3 | 2 | 1 | 9 |

`gapless_1` to `gapless_3`: a line for every component of three introns or more, 12 of 27 (`long/shared.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 3 | 1 | 0 | 3 | 9 | 7 | 1 | 3 | 1 | 3 | 3 | 1 | 1 |
| 3 | 8 | 8 | 1 | 1 | 7 | 291 | 271 | 0 | 8 | 1 | 28 | 11 | 1 | 6 |
| 5 | 3 | 3 | 2 | 1 | 2 | 176 | 174 | 1 | 2 | 2 | 3 | 3 | 1 | 1 |
| 7 | 5 | 5 | 1 | 2 | 3 | 444 | 236 | 0 | 5 | 1 | 10 | 8 | 1 | 168 |
| 8 | 3 | 3 | 1 | 1 | 2 | 185 | 180 | 0 | 3 | 1 | 3 | 2 | 2 | 3 |
| 11 | 6 | 6 | 6 | 6 | 0 | 162 | 30 | 12 | 2 | 5 | 15 | 15 | 12 | 30 |
| 13 | 8 | 8 | 1 | 0 | 8 | 530 | 452 | 0 | 8 | 1 | 28 | 14 | 1 | 25 |
| 18 | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| 21 | 3 | 3 | 1 | 0 | 3 | 17 | 11 | 1 | 3 | 1 | 3 | 3 | 1 | 5 |
| 22 | 3 | 3 | 1 | 0 | 3 | 17 | 13 | 0 | 3 | 1 | 3 | 2 | 1 | 3 |
| 24 | 3 | 3 | 3 | 0 | 3 | 9 | 3 | 3 | 1 | 3 | 3 | 3 | 3 | 3 |
| 25 | 4 | 4 | 3 | 2 | 2 | 199 | 192 | 0 | 4 | 1 | 6 | 3 | 1 | 5 |

`gapless_1` to `gapless_5`: a line for every component of three introns or more, 22 of 36 (`long/shared.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 3 | 0 | 3 | 71 | 43 | 1 | 3 | 1 | 3 | 3 | 1 | 27 |
| 2 | 5 | 5 | 1 | 1 | 4 | 176 | 153 | 0 | 5 | 1 | 10 | 6 | 1 | 10 |
| 3 | 3 | 3 | 3 | 1 | 2 | 107 | 99 | 2 | 3 | 1 | 3 | 3 | 2 | 5 |
| 4 | 10 | 10 | 1 | 2 | 8 | 451 | 272 | 0 | 10 | 1 | 45 | 17 | 1 | 153 |
| 6 | 3 | 3 | 2 | 1 | 2 | 178 | 174 | 1 | 3 | 1 | 3 | 3 | 1 | 3 |
| 7 | 5 | 5 | 1 | 1 | 4 | 221 | 199 | 0 | 5 | 1 | 10 | 5 | 1 | 10 |
| 8 | 7 | 7 | 1 | 2 | 5 | 449 | 236 | 0 | 7 | 1 | 21 | 12 | 1 | 168 |
| 10 | 3 | 3 | 1 | 1 | 2 | 188 | 180 | 0 | 3 | 1 | 3 | 2 | 4 | 4 |
| 14 | 6 | 6 | 6 | 6 | 0 | 168 | 32 | 12 | 2 | 5 | 15 | 15 | 12 | 31 |
| 16 | 6 | 6 | 4 | 2 | 4 | 225 | 213 | 0 | 6 | 1 | 15 | 7 | 1 | 5 |
| 17 | 3 | 3 | 1 | 1 | 2 | 187 | 183 | 0 | 3 | 1 | 3 | 2 | 1 | 3 |
| 18 | 4 | 4 | 2 | 3 | 1 | 283 | 161 | 0 | 4 | 1 | 6 | 4 | 1 | 67 |
| 19 | 8 | 8 | 1 | 0 | 8 | 2,312 | 641 | 0 | 8 | 1 | 28 | 28 | 1 | 397 |
| 20 | 3 | 3 | 1 | 2 | 1 | 263 | 160 | 4 | 3 | 1 | 3 | 3 | 4 | 75 |
| 21 | 6 | 6 | 1 | 1 | 5 | 149 | 137 | 0 | 5 | 2 | 15 | 6 | 1 | 3 |
| 22 | 22 | 22 | 22 | 22 | 0 | 2,043 | 823 | 0 | 9 | 14 | 231 | 231 | 29 | 61 |
| 24 | 7 | 7 | 3 | 0 | 7 | 58 | 32 | 0 | 5 | 3 | 21 | 10 | 1 | 8 |
| 29 | 3 | 3 | 2 | 1 | 2 | 167 | 164 | 0 | 3 | 1 | 3 | 2 | 1 | 2 |
| 31 | 3 | 3 | 1 | 0 | 3 | 28 | 18 | 1 | 3 | 1 | 3 | 3 | 1 | 7 |
| 32 | 3 | 3 | 3 | 0 | 3 | 9 | 3 | 3 | 1 | 3 | 3 | 3 | 3 | 3 |
| 33 | 3 | 3 | 1 | 1 | 2 | 182 | 173 | 0 | 3 | 1 | 3 | 2 | 1 | 8 |
| 35 | 3 | 3 | 1 | 1 | 2 | 232 | 222 | 0 | 3 | 1 | 3 | 2 | 1 | 9 |

`aligned_5_and_boundary_aligned` to `gapless_5`: a line for every component of three introns or more, 23 of 38 (`long/shared.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 3 | 0 | 3 | 71 | 43 | 1 | 3 | 1 | 3 | 3 | 1 | 27 |
| 2 | 5 | 5 | 1 | 1 | 4 | 180 | 153 | 0 | 5 | 1 | 10 | 6 | 1 | 10 |
| 3 | 3 | 3 | 3 | 1 | 2 | 109 | 101 | 2 | 3 | 1 | 3 | 3 | 2 | 5 |
| 4 | 10 | 10 | 1 | 2 | 8 | 458 | 272 | 0 | 10 | 1 | 45 | 20 | 1 | 153 |
| 5 | 3 | 3 | 2 | 3 | 0 | 415 | 191 | 66 | 3 | 1 | 3 | 3 | 66 | 153 |
| 6 | 3 | 3 | 2 | 1 | 2 | 180 | 176 | 1 | 3 | 1 | 3 | 3 | 1 | 3 |
| 7 | 5 | 5 | 1 | 1 | 4 | 224 | 199 | 0 | 5 | 1 | 10 | 6 | 1 | 10 |
| 8 | 7 | 7 | 1 | 2 | 5 | 405 | 235 | 0 | 7 | 1 | 21 | 12 | 1 | 125 |
| 10 | 3 | 3 | 1 | 1 | 2 | 188 | 180 | 0 | 3 | 1 | 3 | 2 | 4 | 4 |
| 14 | 6 | 6 | 6 | 6 | 0 | 168 | 32 | 12 | 2 | 5 | 15 | 15 | 12 | 31 |
| 16 | 4 | 4 | 2 | 2 | 2 | 199 | 182 | 0 | 4 | 1 | 6 | 3 | 3 | 7 |
| 17 | 6 | 6 | 4 | 2 | 4 | 225 | 213 | 0 | 6 | 1 | 15 | 7 | 1 | 5 |
| 19 | 3 | 3 | 1 | 1 | 2 | 187 | 183 | 0 | 3 | 1 | 3 | 2 | 1 | 3 |
| 20 | 4 | 4 | 2 | 3 | 1 | 283 | 161 | 0 | 4 | 1 | 6 | 4 | 1 | 67 |
| 21 | 8 | 8 | 1 | 0 | 8 | 1,291 | 538 | 0 | 8 | 1 | 28 | 26 | 1 | 185 |
| 23 | 7 | 7 | 1 | 2 | 5 | 297 | 143 | 0 | 6 | 2 | 21 | 12 | 1 | 138 |
| 24 | 22 | 22 | 22 | 22 | 0 | 2,043 | 823 | 0 | 9 | 14 | 231 | 231 | 29 | 61 |
| 26 | 7 | 7 | 3 | 0 | 7 | 58 | 32 | 0 | 5 | 3 | 21 | 10 | 1 | 8 |
| 31 | 3 | 3 | 2 | 1 | 2 | 169 | 166 | 0 | 3 | 1 | 3 | 2 | 1 | 2 |
| 33 | 3 | 3 | 1 | 0 | 3 | 28 | 18 | 1 | 3 | 1 | 3 | 3 | 1 | 7 |
| 34 | 3 | 3 | 3 | 0 | 3 | 9 | 3 | 3 | 1 | 3 | 3 | 3 | 3 | 3 |
| 35 | 3 | 3 | 1 | 1 | 2 | 186 | 177 | 0 | 3 | 1 | 3 | 2 | 1 | 8 |
| 37 | 3 | 3 | 1 | 1 | 2 | 232 | 223 | 0 | 3 | 1 | 3 | 2 | 1 | 8 |


### The four groups

**The molecules at an intron that each group loses, known beforehand:** in each cell the number of the specification and then that of this run (`long/shared.shared_groups.tsv`, the column `lost_sum`): **[ran]**

| Group | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |  |
|---|---:|---:|---:|---:|---|
| `left_insertion_of_3_after_2` | 1,220, 1,220 | 1,220, 1,220 | 1,220, 1,220 | 1,220, 1,220 | holds |
| `same_summary_of_14` | 854, 854 | 854, 854 | 854, 854 | 854, 854 | holds |
| `same_summary_of_5` | 160, 160 | 150, 150 | 155, 155 | 155, 155 | holds |
| `same_summary_of_2` | 112, 112 | 0, 0 | 112, 112 | 112, 112 | holds |

**The four groups, under each pair of rules** (`long/shared.shared_groups.tsv`). Every intron of every group is called under the first rule of each pair, so every one has a loss set and a line. The smallest overlap is over all pairs of introns of the group, and is 0 when two of them share nothing: **[ran]**

| Pair of rules | Group | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap of two | Largest overlap of two |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | `left_insertion_of_3_after_2` | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| `as_now` to `gapless_5` | `same_summary_of_14` | 14 | 14 | 14 | 14 | 0 | 854 | 61 | 61 | 1 | 14 | 91 | 91 | 61 | 61 |
| `as_now` to `gapless_5` | `same_summary_of_5` | 5 | 5 | 5 | 5 | 0 | 160 | 32 | 32 | 1 | 5 | 10 | 10 | 32 | 32 |
| `as_now` to `gapless_5` | `same_summary_of_2` | 2 | 1 | 2 | 2 | 0 | 112 | 56 | 56 | 1 | 2 | 1 | 1 | 56 | 56 |
| `gapless_1` to `gapless_3` | `left_insertion_of_3_after_2` | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| `gapless_1` to `gapless_3` | `same_summary_of_14` | 14 | 14 | 14 | 14 | 0 | 854 | 61 | 61 | 1 | 14 | 91 | 91 | 61 | 61 |
| `gapless_1` to `gapless_3` | `same_summary_of_5` | 5 | 5 | 5 | 5 | 0 | 150 | 30 | 30 | 1 | 5 | 10 | 10 | 30 | 30 |
| `gapless_1` to `gapless_3` | `same_summary_of_2` | 2 | 1 | 2 | 0 | 2 | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 0 |
| `gapless_1` to `gapless_5` | `left_insertion_of_3_after_2` | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| `gapless_1` to `gapless_5` | `same_summary_of_14` | 14 | 14 | 14 | 14 | 0 | 854 | 61 | 61 | 1 | 14 | 91 | 91 | 61 | 61 |
| `gapless_1` to `gapless_5` | `same_summary_of_5` | 5 | 5 | 5 | 5 | 0 | 155 | 31 | 31 | 1 | 5 | 10 | 10 | 31 | 31 |
| `gapless_1` to `gapless_5` | `same_summary_of_2` | 2 | 1 | 2 | 2 | 0 | 112 | 56 | 56 | 1 | 2 | 1 | 1 | 56 | 56 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `left_insertion_of_3_after_2` | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `same_summary_of_14` | 14 | 14 | 14 | 14 | 0 | 854 | 61 | 61 | 1 | 14 | 91 | 91 | 61 | 61 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `same_summary_of_5` | 5 | 5 | 5 | 5 | 0 | 155 | 31 | 31 | 1 | 5 | 10 | 10 | 31 | 31 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `same_summary_of_2` | 2 | 1 | 2 | 2 | 0 | 112 | 56 | 56 | 1 | 2 | 1 | 1 | 56 | 56 |

**What the counts show for each group, and no more.** `gapless_1` to `gapless_5` is the comparison that the groups were made from, and the other three pairs say how much the answer depends on the pair. That introns have one loss set does not say why, and the run says of no gene that it is a copy of another. **[read]** (the specification)

- **`left_insertion_of_3_after_2`,** `gapless_1` to `gapless_5`: its 21 introns (21 distinct intervals) have 8 distinct loss sets that overlap, every two of them, by 29 to 61 molecules. 14 of the introns have one set. The 1,220 molecules at an intron are 61 molecules, and no molecule is in all of the sets. The counts are the same under the other three pairs of rules. **[ran]**
- **`same_summary_of_14`,** `gapless_1` to `gapless_5`: its 14 introns (14 distinct intervals) have one loss set: the 854 molecules at an intron are 61 molecules, each lost at every one of them. The counts are the same under the other three pairs of rules. **[ran]**
- **`same_summary_of_5`,** `gapless_1` to `gapless_5`: its 5 introns (5 distinct intervals) have one loss set: the 155 molecules at an intron are 31 molecules, each lost at every one of them. The counts are the same under `aligned_5_and_boundary_aligned` to `gapless_5`. Under `as_now` to `gapless_5`: its 5 introns (5 distinct intervals) have one loss set: the 160 molecules at an intron are 32 molecules, each lost at every one of them. Under `gapless_1` to `gapless_3`: its 5 introns (5 distinct intervals) have one loss set: the 150 molecules at an intron are 30 molecules, each lost at every one of them. **[ran]**
- **`same_summary_of_2`,** `gapless_1` to `gapless_5`: its 2 introns (1 distinct interval) have one loss set: the 112 molecules at an intron are 56 molecules, each lost at every one of them. The counts are the same under `as_now` to `gapless_5` and `aligned_5_and_boundary_aligned` to `gapless_5`. Under `gapless_1` to `gapless_3`: both sets are empty: its 2 introns (1 distinct interval) lose no molecule under this pair of rules, so the counts do not say that they lost the same molecules. **[ran]**

**Where the introns of the groups lie among the components and the same sets** (`long/shared.shared_introns.tsv`, the columns `component` and `same_set`, and `long/shared.shared_components.tsv`). A component can hold an intron that is in no group: **[ran]**

| Group | Pair of rules | Its introns by component | By same set |
|---|---|---|---|
| `left_insertion_of_3_after_2` | `as_now` to `gapless_5` | 21 in component 29, which has 22 introns | 14 in one same set |
| `left_insertion_of_3_after_2` | `gapless_1` to `gapless_3` | 21 in component 18, which has 21 introns | 14 in one same set |
| `left_insertion_of_3_after_2` | `gapless_1` to `gapless_5` | 21 in component 22, which has 22 introns | 14 in one same set |
| `left_insertion_of_3_after_2` | `aligned_5_and_boundary_aligned` to `gapless_5` | 21 in component 24, which has 22 introns | 14 in one same set |
| `same_summary_of_14` | `as_now` to `gapless_5` | 14 in component 29, which has 22 introns | 14 in one same set |
| `same_summary_of_14` | `gapless_1` to `gapless_3` | 14 in component 18, which has 21 introns | 14 in one same set |
| `same_summary_of_14` | `gapless_1` to `gapless_5` | 14 in component 22, which has 22 introns | 14 in one same set |
| `same_summary_of_14` | `aligned_5_and_boundary_aligned` to `gapless_5` | 14 in component 24, which has 22 introns | 14 in one same set |
| `same_summary_of_5` | `as_now` to `gapless_5` | 5 in component 15, which has 6 introns | 5 in one same set |
| `same_summary_of_5` | `gapless_1` to `gapless_3` | 5 in component 11, which has 6 introns | 5 in one same set |
| `same_summary_of_5` | `gapless_1` to `gapless_5` | 5 in component 14, which has 6 introns | 5 in one same set |
| `same_summary_of_5` | `aligned_5_and_boundary_aligned` to `gapless_5` | 5 in component 14, which has 6 introns | 5 in one same set |
| `same_summary_of_2` | `as_now` to `gapless_5` | 2 in component 17, which has 2 introns | 2 in one same set |
| `same_summary_of_2` | `gapless_1` to `gapless_3` | 2 in no component | none in a same set |
| `same_summary_of_2` | `gapless_1` to `gapless_5` | 2 in component 15, which has 2 introns | 2 in one same set |
| `same_summary_of_2` | `aligned_5_and_boundary_aligned` to `gapless_5` | 2 in component 15, which has 2 introns | 2 in one same set |

**The six lines of `long/shared.shared_group_pairs.tsv` for `gapless_1` to `gapless_5`,** which set the unions of every two groups side by side: **[ran]**

| First group | Second group | Introns in both groups | Union of the first (molecules) | Union of the second (molecules) | Molecules in both unions |
|---|---|---:|---:|---:|---:|
| `left_insertion_of_3_after_2` | `same_summary_of_14` | 14 | 61 | 61 | 61 |
| `left_insertion_of_3_after_2` | `same_summary_of_5` | 0 | 61 | 31 | 0 |
| `left_insertion_of_3_after_2` | `same_summary_of_2` | 0 | 61 | 56 | 0 |
| `same_summary_of_14` | `same_summary_of_5` | 0 | 61 | 31 | 0 |
| `same_summary_of_14` | `same_summary_of_2` | 0 | 61 | 56 | 0 |
| `same_summary_of_5` | `same_summary_of_2` | 0 | 31 | 56 | 0 |


### The genes that lose their last call

**The genes that lose their last call,** each pair of rules apart (`long/shared.shared.tsv` and `long/shared.shared_genes.tsv`, which has a line for every gene: this report lists none). A gene can lose molecules and keep its last call, so the genes with a lost molecule and the genes that lose their last call are two columns. "Shares with another gene" means that both genes lose the molecule at an intron that the first rule calls. A gene that loses its last call can have molecules left under the second rule, at an informative intron under the minimum of ten, and the last column is the largest `most_supporting_to` among them: **[ran]**

| Pair of rules | Genes called under the first | Genes with a lost molecule | Of them, keep a call | Genes that lose their last call | Of those: share a lost molecule with another gene that loses its last call | Share one with any other gene | Have a lost molecule that still counts at another intron of the gene | Have support left under the second rule | The most support that one has left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 219 | 200 | 106 | 94 | 40 | 44 | 5 | 26 | 7 |
| `gapless_1` to `gapless_3` | 200 | 144 | 82 | 62 | 35 | 35 | 2 | 18 | 8 |
| `gapless_1` to `gapless_5` | 200 | 173 | 98 | 75 | 38 | 40 | 2 | 23 | 7 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 200 | 175 | 100 | 75 | 38 | 41 | 2 | 22 | 7 |


### The draw

**The draw of the review agent** (`long/shared.draw.tsv`). Each site uses the starting and ending rules in `long/shared.draw.tsv`. All 13 end at `gapless_5`. The two selected `junction` sites start at `aligned_5_and_boundary_aligned`. The other 11 start at `gapless_1`. **[ran]**

Of all 93 lines of the draw, 87 go from `gapless_1` to `gapless_5` and 6 go from `aligned_5_and_boundary_aligned` to `gapless_5`: every line of a stratum has the rules of that stratum. The loss set of a line is that of its own two rules, and the columns `from` and `to` are shown with every line below. **[ran]**

The sample stays provisional, and nobody looks at a sequence of any site until the review agent has checked both tables. **[read]** (the specification)

**12 of the 13 initial choices stand, and 1 was replaced.** The initial choice `lower_share` rank 6 (`CG9580`, `NC_004354.4` 20,174,865 to 20,174,931, 13 lost molecules from `gapless_1` to `gapless_5`) was passed over. Its conflicts when its stratum closed: shared molecules. 1 line taken by then has 12 of its 13 lost molecules (`lower_share` rank 1). In its place the rule took the reserve of rank 7 of that stratum (`CG5887`, `NT_033777.3` 12,446,315 to 12,446,375, 11 lost molecules from `gapless_1` to `gapless_5`). **No stratum stayed short:** 13 lines are taken, as many as the strata have initial choices. No line that is taken shares a lost molecule with a line taken before it, so the second pass accepted no sharing. **[ran]**

By stratum, in the order of the table: **[ran]**

| Stratum | Lines | Initial choices | Taken | Initial choices that stand | Reserves taken | Passed over | Not reached |
|---|---:|---:|---:|---:|---|---:|---:|
| `cluster` | 21 | 1 | 1 | 1 | . | 0 | 20 |
| `insertion` | 28 | 3 | 3 | 3 | . | 0 | 25 |
| `deletion` | 24 | 3 | 3 | 3 | . | 0 | 21 |
| `junction` | 6 | 2 | 2 | 2 | . | 0 | 4 |
| `lower_share` | 9 | 2 | 2 | 1 | rank 7 | 5 | 2 |
| `retained` | 5 | 2 | 2 | 2 | . | 1 | 2 |

**Every line that was taken, in the order of taking** (13 lines): **[ran]**

| Order of taking | Stratum | Rank | Status in the draw | From | To | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost molecules | Lines taken before that share a molecule | Its molecules that they have |
|---:|---|---:|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | `cluster` | 1 | initial | `gapless_1` | `gapless_5` | `CG46509` | `NC_004354.4` | 22,173,001 | 22,173,073 | 61 | 0 | 61 | 0 | 0 |
| 2 | `insertion` | 1 | initial | `gapless_1` | `gapless_5` | `CG8331` | `NT_033778.4` | 14,170,723 | 14,172,289 | 229 | 8 | 221 | 0 | 0 |
| 3 | `insertion` | 2 | initial | `gapless_1` | `gapless_5` | `CG4766` | `NC_004354.4` | 5,998,823 | 5,998,946 | 133 | 0 | 133 | 0 | 0 |
| 4 | `insertion` | 3 | initial | `gapless_1` | `gapless_5` | `CG4021` | `NT_033778.4` | 21,774,168 | 21,774,250 | 102 | 2 | 100 | 0 | 0 |
| 5 | `deletion` | 1 | initial | `gapless_1` | `gapless_5` | `CG17632` | `NT_033778.4` | 23,529,627 | 23,537,148 | 97 | 2 | 95 | 0 | 0 |
| 6 | `deletion` | 2 | initial | `gapless_1` | `gapless_5` | `CG7589` | `NT_037436.4` | 17,473,447 | 17,473,691 | 166 | 0 | 166 | 0 | 0 |
| 7 | `deletion` | 3 | initial | `gapless_1` | `gapless_5` | `CG33556` | `NT_037436.4` | 7,095,401 | 7,111,063 | 71 | 0 | 71 | 0 | 0 |
| 8 | `junction` | 1 | initial | `aligned_5_and_boundary_aligned` | `gapless_5` | `CG7900` | `NT_033777.3` | 8,101,814 | 8,104,845 | 94 | 0 | 94 | 0 | 0 |
| 9 | `junction` | 2 | initial | `aligned_5_and_boundary_aligned` | `gapless_5` | `CG32443` | `NT_037436.4` | 21,306,199 | 21,315,305 | 201 | 1 | 200 | 0 | 0 |
| 10 | `lower_share` | 1 | initial | `gapless_1` | `gapless_5` | `CG46275` | `NC_004354.4` | 20,198,132 | 20,198,198 | 32 | 1 | 31 | 0 | 0 |
| 11 | `lower_share` | 7 | reserve | `gapless_1` | `gapless_5` | `CG5887` | `NT_033777.3` | 12,446,315 | 12,446,375 | 11 | 0 | 11 | 0 | 0 |
| 12 | `retained` | 1 | initial | `gapless_1` | `gapless_5` | `CG10327` | `NT_033778.4` | 23,860,516 | 23,860,570 | 157 | 146 | 11 | 0 | 0 |
| 13 | `retained` | 3 | initial | `gapless_1` | `gapless_5` | `CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 160 | 82 | 78 | 0 | 0 |

**Every line that was passed over** (6 lines), with its conflicts when its stratum closed, which can be more than kept it out when it was first asked. The other 74 lines are `not_reached`: their stratum was full before their rank came: **[ran]**

| Stratum | Rank | Status in the draw | From | To | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost molecules | Its conflicts when its stratum closed | Lines taken by then that share a molecule | Its molecules that they have |
|---|---:|---|---|---|---|---|---:|---:|---:|---:|---:|---|---:|---:|
| `lower_share` | 2 | reserve | `gapless_1` | `gapless_5` | `CG46276` | `NC_004354.4` | 20,205,856 | 20,205,922 | 32 | 1 | 31 | the same summary, shared molecules | 1 | 31 |
| `lower_share` | 3 | reserve | `gapless_1` | `gapless_5` | `CG33497` | `NC_004354.4` | 20,182,692 | 20,182,758 | 32 | 1 | 31 | the same summary, shared molecules | 1 | 31 |
| `lower_share` | 4 | reserve | `gapless_1` | `gapless_5` | `CG18000` | `NC_004354.4` | 20,229,073 | 20,229,139 | 32 | 1 | 31 | the same summary, shared molecules | 1 | 31 |
| `lower_share` | 5 | reserve | `gapless_1` | `gapless_5` | `CG32823` | `NC_004354.4` | 20,190,416 | 20,190,482 | 32 | 1 | 31 | the same summary, shared molecules | 1 | 31 |
| `lower_share` | 6 | initial | `gapless_1` | `gapless_5` | `CG9580` | `NC_004354.4` | 20,174,865 | 20,174,931 | 14 | 1 | 13 | shared molecules | 1 | 12 |
| `retained` | 2 | reserve | `gapless_1` | `gapless_5` | `CG8331` | `NT_033778.4` | 14,172,684 | 14,172,746 | 229 | 219 | 10 | the gene, shared molecules | 1 | 9 |

**`long/shared.draw_pairs.tsv`, whole** (6 lines): the pairs of lines that share a lost molecule, of a line and a line that it was set against: **[ran]**

| First line | Its rules | Second line | Its rules | Lost molecules of the first | Of the second | In both | Both taken |
|---|---|---|---|---:|---:|---:|---|
| `insertion` rank 1 | `gapless_1` to `gapless_5` | `retained` rank 2 | `gapless_1` to `gapless_5` | 221 | 10 | 9 | no |
| `lower_share` rank 1 | `gapless_1` to `gapless_5` | `lower_share` rank 2 | `gapless_1` to `gapless_5` | 31 | 31 | 31 | no |
| `lower_share` rank 1 | `gapless_1` to `gapless_5` | `lower_share` rank 3 | `gapless_1` to `gapless_5` | 31 | 31 | 31 | no |
| `lower_share` rank 1 | `gapless_1` to `gapless_5` | `lower_share` rank 4 | `gapless_1` to `gapless_5` | 31 | 31 | 31 | no |
| `lower_share` rank 1 | `gapless_1` to `gapless_5` | `lower_share` rank 5 | `gapless_1` to `gapless_5` | 31 | 31 | 31 | no |
| `lower_share` rank 1 | `gapless_1` to `gapless_5` | `lower_share` rank 6 | `gapless_1` to `gapless_5` | 31 | 13 | 12 | no |

**The overlap among the sites that are taken:** 0 lines of `long/shared.draw_pairs.tsv` have `both_taken` = `yes`. All 6 lines of the table are of a line that was passed over, and are there so that the table can be checked. **[ran]**


## 8. Step B, part S: the same on the pairs of ISO1, rows of run 013

**A molecule is a pair here.** No groups and no draw: among the introns that lose the call on the pairs, run 016 has no two with one summary, and the draw is of the long reads. The genes of this part have the prefix `Dmel_` in the tables. **[read]** (the specification, and the tables)

### What the commands printed

`shared_loss.py` printed, on standard output (`provenance/run-logs/B.shared.out.txt`, which is empty): **[ran]**

and on standard error (`provenance/run-logs/B.shared.txt`): **[ran]**

```
as_now to gapless_5: 12701 molecules lost at 184 introns that are called
gapless_1 to gapless_3: 8559 molecules lost at 173 introns that are called
gapless_1 to gapless_5: 9373 molecules lost at 173 introns that are called
aligned_5_and_boundary_aligned to gapless_5: 9152 molecules lost at 173 introns that are called
```

**Every line that `shared_adds_up.py` printed,** on standard output (`provenance/run-logs/B.adds_up.out.txt`): **[ran]**

```
holds: as_now to gapless_5: 184 introns called under as_now, with their support
holds: as_now to gapless_5: 8 pairs of introns that share a lost molecule
holds: as_now to gapless_5: 1 same sets and 6 components, by the pairs
holds: as_now to gapless_5: 12701 molecules lost, which add up to the loss sets
holds: as_now to gapless_5: 134 genes called, 10 lose their last call
holds: as_now to gapless_5: the 28 counts of .shared.tsv
holds: gapless_1 to gapless_3: 173 introns called under gapless_1, with their support
holds: gapless_1 to gapless_3: the molecules lost at each are those of --lost
holds: gapless_1 to gapless_3: 2 pairs of introns that share a lost molecule
holds: gapless_1 to gapless_3: 0 same sets and 2 components, by the pairs
holds: gapless_1 to gapless_3: 8559 molecules lost, which add up to the loss sets
holds: gapless_1 to gapless_3: 130 genes called, 3 lose their last call
holds: gapless_1 to gapless_3: the 28 counts of .shared.tsv
holds: gapless_1 to gapless_5: 173 introns called under gapless_1, with their support
holds: gapless_1 to gapless_5: the molecules lost at each are those of --lost
holds: gapless_1 to gapless_5: 5 pairs of introns that share a lost molecule
holds: gapless_1 to gapless_5: 1 same sets and 3 components, by the pairs
holds: gapless_1 to gapless_5: 9373 molecules lost, which add up to the loss sets
holds: gapless_1 to gapless_5: 130 genes called, 6 lose their last call
holds: gapless_1 to gapless_5: the 28 counts of .shared.tsv
holds: aligned_5_and_boundary_aligned to gapless_5: 173 introns called under aligned_5_and_boundary_aligned, with their support
holds: aligned_5_and_boundary_aligned to gapless_5: the molecules lost at each are those of --lost
holds: aligned_5_and_boundary_aligned to gapless_5: 2 pairs of introns that share a lost molecule
holds: aligned_5_and_boundary_aligned to gapless_5: 1 same sets and 2 components, by the pairs
holds: aligned_5_and_boundary_aligned to gapless_5: 9152 molecules lost, which add up to the loss sets
holds: aligned_5_and_boundary_aligned to gapless_5: 131 genes called, 7 lose their last call
holds: aligned_5_and_boundary_aligned to gapless_5: the 28 counts of .shared.tsv
counted: as_now to gapless_5: introns_called_from: 184
counted: as_now to gapless_5: introns_losing_the_call: 22
counted: as_now to gapless_5: molecule_introns_lost: 13749
counted: as_now to gapless_5: molecules_lost: 12701
counted: as_now to gapless_5: molecules_lost_at_more_introns: 904
counted: as_now to gapless_5: molecules_lost_in_more_genes: 111
counted: as_now to gapless_5: overlapping_pairs: 8
counted: as_now to gapless_5: same_sets: 1
counted: as_now to gapless_5: introns_in_same_sets: 2
counted: as_now to gapless_5: components: 6
counted: as_now to gapless_5: introns_in_components: 13
counted: as_now to gapless_5: genes_called_from: 134
counted: as_now to gapless_5: genes_losing_the_last_call: 10
counted: as_now to gapless_5: losing_genes_sharing_with_a_losing_gene: 0
counted: as_now to gapless_5: losing_genes_sharing_with_a_gene: 1
counted: as_now to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 1
counted: as_now to gapless_5: losing_genes_with_support_left: 2
counted: gapless_1 to gapless_3: introns_called_from: 173
counted: gapless_1 to gapless_3: introns_losing_the_call: 5
counted: gapless_1 to gapless_3: molecule_introns_lost: 8616
counted: gapless_1 to gapless_3: molecules_lost: 8559
counted: gapless_1 to gapless_3: molecules_lost_at_more_introns: 57
counted: gapless_1 to gapless_3: molecules_lost_in_more_genes: 56
counted: gapless_1 to gapless_3: overlapping_pairs: 2
counted: gapless_1 to gapless_3: same_sets: 0
counted: gapless_1 to gapless_3: introns_in_same_sets: 0
counted: gapless_1 to gapless_3: components: 2
counted: gapless_1 to gapless_3: introns_in_components: 4
counted: gapless_1 to gapless_3: genes_called_from: 130
counted: gapless_1 to gapless_3: genes_losing_the_last_call: 3
counted: gapless_1 to gapless_3: losing_genes_sharing_with_a_losing_gene: 0
counted: gapless_1 to gapless_3: losing_genes_sharing_with_a_gene: 0
counted: gapless_1 to gapless_3: losing_genes_with_a_lost_molecule_kept_in_the_gene: 0
counted: gapless_1 to gapless_3: losing_genes_with_support_left: 0
counted: gapless_1 to gapless_5: introns_called_from: 173
counted: gapless_1 to gapless_5: introns_losing_the_call: 11
counted: gapless_1 to gapless_5: molecule_introns_lost: 9477
counted: gapless_1 to gapless_5: molecules_lost: 9373
counted: gapless_1 to gapless_5: molecules_lost_at_more_introns: 104
counted: gapless_1 to gapless_5: molecules_lost_in_more_genes: 56
counted: gapless_1 to gapless_5: overlapping_pairs: 5
counted: gapless_1 to gapless_5: same_sets: 1
counted: gapless_1 to gapless_5: introns_in_same_sets: 2
counted: gapless_1 to gapless_5: components: 3
counted: gapless_1 to gapless_5: introns_in_components: 7
counted: gapless_1 to gapless_5: genes_called_from: 130
counted: gapless_1 to gapless_5: genes_losing_the_last_call: 6
counted: gapless_1 to gapless_5: losing_genes_sharing_with_a_losing_gene: 0
counted: gapless_1 to gapless_5: losing_genes_sharing_with_a_gene: 1
counted: gapless_1 to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 1
counted: gapless_1 to gapless_5: losing_genes_with_support_left: 2
counted: aligned_5_and_boundary_aligned to gapless_5: introns_called_from: 173
counted: aligned_5_and_boundary_aligned to gapless_5: introns_losing_the_call: 11
counted: aligned_5_and_boundary_aligned to gapless_5: molecule_introns_lost: 9208
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost: 9152
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost_at_more_introns: 56
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost_in_more_genes: 55
counted: aligned_5_and_boundary_aligned to gapless_5: overlapping_pairs: 2
counted: aligned_5_and_boundary_aligned to gapless_5: same_sets: 1
counted: aligned_5_and_boundary_aligned to gapless_5: introns_in_same_sets: 2
counted: aligned_5_and_boundary_aligned to gapless_5: components: 2
counted: aligned_5_and_boundary_aligned to gapless_5: introns_in_components: 4
counted: aligned_5_and_boundary_aligned to gapless_5: genes_called_from: 131
counted: aligned_5_and_boundary_aligned to gapless_5: genes_losing_the_last_call: 7
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_sharing_with_a_losing_gene: 0
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_sharing_with_a_gene: 1
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 1
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_with_support_left: 2
counted: genes that lose their last call to gapless_5, from as_now and from gapless_1: 6 from both, 10 from one or the other
counted: genes that lose their last call to gapless_5, from as_now and from aligned_5_and_boundary_aligned: 7 from both, 10 from one or the other
counted: genes that lose their last call to gapless_5, from gapless_1 and from aligned_5_and_boundary_aligned: 4 from both, 9 from one or the other
counted: genes that lose their last call to gapless_5 from as_now, and from none of gapless_1 and aligned_5_and_boundary_aligned: 1
```

and on standard error (`provenance/run-logs/B.adds_up.txt`): **[ran]**

```
every check holds
```


**The lines that begin with `counted:` are above. Beside the table of the specification** (the counts of this run are those of `short/shared.run013.shared.tsv`): **[ran]**

| Pair of rules |  | Introns called under the first | Lose the call | Molecules at an intron lost | At introns that lose the call | At introns that keep it | Genes called under the first | Genes that lose their last call | Of those, with support left under the second rule |  |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `as_now` to `gapless_5` | the specification | 184 | 22 | 13,749 | 13,295 | 454 | 134 | 10 | 2 |  |
|  | this run | 184 | 22 | 13,749 | 13,295 | 454 | 134 | 10 | 2 | holds |
| `gapless_1` to `gapless_3` | the specification | 173 | 5 | 8,616 | 469 | 8,147 | 130 | 3 | 0 |  |
|  | this run | 173 | 5 | 8,616 | 469 | 8,147 | 130 | 3 | 0 | holds |
| `gapless_1` to `gapless_5` | the specification | 173 | 11 | 9,477 | 9,225 | 252 | 130 | 6 | 2 |  |
|  | this run | 173 | 11 | 9,477 | 9,225 | 252 | 130 | 6 | 2 | holds |
| `aligned_5_and_boundary_aligned` to `gapless_5` | the specification | 173 | 11 | 9,208 | 8,983 | 225 | 131 | 7 | 2 |  |
|  | this run | 173 | 11 | 9,208 | 8,983 | 225 | 131 | 7 | 2 | holds |

**The genes that lose their last call to `gapless_5`, by their names** (`short/shared.run013.shared_genes.tsv`): 4 lose it from both `gapless_1` and the nominated condition, 9 from one or the other, and 1 of the 10 from the caller as it is are among neither. The specification says 4, 9, and 1: holds. The lines that the second command prints for them, once: **[ran]**

```
counted: genes that lose their last call to gapless_5, from as_now and from gapless_1: 6 from both, 10 from one or the other
counted: genes that lose their last call to gapless_5, from as_now and from aligned_5_and_boundary_aligned: 7 from both, 10 from one or the other
counted: genes that lose their last call to gapless_5, from gapless_1 and from aligned_5_and_boundary_aligned: 4 from both, 9 from one or the other
counted: genes that lose their last call to gapless_5 from as_now, and from none of gapless_1 and aligned_5_and_boundary_aligned: 1
```


### The molecules at an intron, and the molecules

**The molecules at an intron lost, and the molecules lost** (`short/shared.run013.shared.tsv`). A number of molecules at an intron adds over introns, and a number of molecules is the size of a union. "At both" are the molecules that are lost at an intron that loses the call and at one that keeps it, so the two numbers of molecules add up to the molecules lost with these counted once: **[ran]**

| Pair of rules | Molecules at an intron lost | Molecules lost | At an intron where the call is lost: molecules at an intron | Molecules | Where the call is kept: molecules at an intron | Molecules | Molecules lost at both |
|---|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 13,749 | 12,701 | 13,295 | 12,360 | 454 | 453 | 112 |
| `gapless_1` to `gapless_3` | 8,616 | 8,559 | 469 | 469 | 8,147 | 8,090 | 0 |
| `gapless_1` to `gapless_5` | 9,477 | 9,373 | 9,225 | 9,178 | 252 | 251 | 56 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 9,208 | 9,152 | 8,983 | 8,983 | 225 | 224 | 55 |

**The lost molecules by where they are lost** (`short/shared.run013.shared_molecules.tsv`), a molecule once. An intron here is one that the first rule calls, and "another intron" in the last two lines is any other intron, called or not: **[ran]**

| Molecules lost | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |
|---|---:|---:|---:|---:|
| all | 12,701 | 8,559 | 9,373 | 9,152 |
| at one intron | 11,797 | 8,502 | 9,269 | 9,096 |
| at two introns | 760 | 57 | 104 | 56 |
| at three to five introns | 144 | 0 | 0 | 0 |
| at six introns or more | 0 | 0 | 0 | 0 |
| in one gene | 12,590 | 8,503 | 9,317 | 9,097 |
| in two genes | 111 | 56 | 56 | 55 |
| in three genes or more | 0 | 0 | 0 | 0 |
| still count under the second rule at another intron | 4,203 | 3,985 | 3,999 | 4,086 |
| of those, at an intron of a gene that they are lost in | 248 | 91 | 48 | 131 |


### The same sets and the overlaps

**The same sets and the overlaps** (`short/shared.run013.shared.tsv`, `.shared_introns.tsv`, `.shared_pairs.tsv`, and `.shared_components.tsv`). Two introns have the same set when each has every lost molecule of the other. A component is every intron that is joined to another by an overlap, directly or through others, and a chain of overlaps need not have a molecule in common: the column "in all of them" says whether a component has: **[ran]**

|  | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |
|---|---:|---:|---:|---:|
| Pairs of introns that share a lost molecule | 8 | 2 | 5 | 2 |
| Of them, with the same set | 1 | 0 | 1 | 1 |
| Introns that share a lost molecule with another | 13 | 4 | 7 | 4 |
| Same sets with two introns or more | 1 | 0 | 1 | 1 |
| Introns that they hold | 2 | 0 | 2 | 2 |
| Introns of each same set | 2 | . | 2 | 2 |
| Components | 6 | 2 | 3 | 2 |
| Introns in components | 13 | 4 | 7 | 4 |
| Components of three introns or more | 1 | 0 | 1 | 0 |

`as_now` to `gapless_5`: a line for every component of three introns or more, 1 of 6 (`short/shared.run013.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 3 | 3 | 1 | 3 | 0 | 2,932 | 2,061 | 144 | 3 | 1 | 3 | 3 | 268 | 426 |

`gapless_1` to `gapless_3`: no component has three introns or more. **[ran]**

`gapless_1` to `gapless_5`: a line for every component of three introns or more, 1 of 3 (`short/shared.run013.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 3 | 1 | 3 | 0 | 656 | 609 | 0 | 3 | 1 | 3 | 3 | 2 | 42 |

`aligned_5_and_boundary_aligned` to `gapless_5`: no component has three introns or more. **[ran]**


### The genes that lose their last call

**The genes that lose their last call,** each pair of rules apart (`short/shared.run013.shared.tsv` and `short/shared.run013.shared_genes.tsv`, which has a line for every gene: this report lists none). A gene can lose molecules and keep its last call, so the genes with a lost molecule and the genes that lose their last call are two columns. "Shares with another gene" means that both genes lose the molecule at an intron that the first rule calls. A gene that loses its last call can have molecules left under the second rule, at an informative intron under the minimum of ten, and the last column is the largest `most_supporting_to` among them: **[ran]**

| Pair of rules | Genes called under the first | Genes with a lost molecule | Of them, keep a call | Genes that lose their last call | Of those: share a lost molecule with another gene that loses its last call | Share one with any other gene | Have a lost molecule that still counts at another intron of the gene | Have support left under the second rule | The most support that one has left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 134 | 24 | 14 | 10 | 0 | 1 | 1 | 2 | 9 |
| `gapless_1` to `gapless_3` | 130 | 13 | 10 | 3 | 0 | 0 | 0 | 0 | 0 |
| `gapless_1` to `gapless_5` | 130 | 15 | 9 | 6 | 0 | 1 | 1 | 2 | 9 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 131 | 18 | 11 | 7 | 0 | 1 | 1 | 2 | 9 |


### The intron that the specification names

**`Dmel_CR45851` on `NW_007931121.1`, from 36,404 to 37,482.** The specification says that it has 7,340 of the 9,477 molecules at an intron that are lost from `gapless_1` to `gapless_5`. The run found 7,340 of 9,477: holds. Its lines of `short/shared.run013.shared_introns.tsv` under the four pairs of rules: **[ran]**

| Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Lost here alone | Lost at another intron too | Of those, at an intron of another gene | Still count at another intron | Of those, at one of the gene | Introns that overlap it | Same set | Component |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---|---|
| `as_now` to `gapless_5` | 7,348 | 0 | 7,348 | no | 7,237 | 111 | 111 | 3,954 | 0 | 1 | . | 5 |
| `gapless_1` to `gapless_3` | 7,340 | 110 | 7,230 | yes | 7,174 | 56 | 56 | 3,894 | 0 | 1 | . | 2 |
| `gapless_1` to `gapless_5` | 7,340 | 0 | 7,340 | no | 7,284 | 56 | 56 | 3,950 | 0 | 1 | . | 3 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 7,348 | 0 | 7,348 | no | 7,293 | 55 | 55 | 3,954 | 0 | 1 | . | 2 |

**Every line of `short/shared.run013.shared_pairs.tsv` that it is on** (4 lines, of 17 in the table): **[ran]**

| Pair of rules | First intron | Second intron | Lost molecules of the first | Of the second | In both | In either | Same set | Same gene | Same interval | First called under the second rule | Second |
|---|---|---|---:|---:|---:|---:|---|---|---|---|---|
| `as_now` to `gapless_5` | `Dmel_CR40596` `NW_007931121.1` 19,586 to 22,815 | `Dmel_CR45851` `NW_007931121.1` 36,404 to 37,482 | 262 | 7,348 | 111 | 7,499 | no | no | no | yes | no |
| `gapless_1` to `gapless_3` | `Dmel_CR40596` `NW_007931121.1` 19,586 to 22,815 | `Dmel_CR45851` `NW_007931121.1` 36,404 to 37,482 | 141 | 7,230 | 56 | 7,315 | no | no | no | yes | yes |
| `gapless_1` to `gapless_5` | `Dmel_CR40596` `NW_007931121.1` 19,586 to 22,815 | `Dmel_CR45851` `NW_007931121.1` 36,404 to 37,482 | 145 | 7,340 | 56 | 7,429 | no | no | no | yes | no |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `Dmel_CR40596` `NW_007931121.1` 19,586 to 22,815 | `Dmel_CR45851` `NW_007931121.1` 36,404 to 37,482 | 117 | 7,348 | 55 | 7,410 | no | no | no | yes | no |


## 9. Step C: resources

Wall time and maximum resident set size of each command, each under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | `shared_loss.py`, part L, with the groups and the draw | 14.34 | 1,825,288 | 1.74 | 0 | `provenance/time/A.shared.time` |
| A | `shared_adds_up.py`, part L | 0.22 | 25,728 | 0.02 | 0 | `provenance/time/A.adds_up.time` |
| B | `shared_loss.py`, part S | 5.22 | 369,760 | 0.35 | 0 | `provenance/time/B.shared.time` |
| B | `shared_adds_up.py`, part S | 0.43 | 19,008 | 0.02 | 0 | `provenance/time/B.adds_up.time` |

By step, the two commands of a step one after the other: **[ran]**

| Step | Wall time, seconds | Peak memory, GiB |
|---|---:|---:|
| A | 14.6 | 1.74 |
| B | 5.6 | 0.35 |

The ten tables of step A and the six of step B, as the jobs wrote them (`provenance/run-logs/sizes_and_lines.A.tsv` and `.B.tsv`, which have their checksums). `long/shared.shared_pairs.tsv` would stay on scratch if it were over 5 MB: **[ran]**

| Table | Bytes | Lines |  |
|---|---:|---:|---|
| `long/shared.draw.tsv` | 19,183 | 94 | in the folder |
| `long/shared.draw_pairs.tsv` | 329 | 7 | in the folder |
| `long/shared.shared.tsv` | 6,333 | 113 | in the folder |
| `long/shared.shared_components.tsv` | 9,006 | 147 | in the folder |
| `long/shared.shared_genes.tsv` | 49,894 | 820 | in the folder |
| `long/shared.shared_group_pairs.tsv` | 1,906 | 25 | in the folder |
| `long/shared.shared_groups.tsv` | 1,615 | 17 | in the folder |
| `long/shared.shared_introns.tsv` | 119,945 | 1,274 | in the folder |
| `long/shared.shared_molecules.tsv` | 17,119 | 464 | in the folder |
| `long/shared.shared_pairs.tsv` | 203,029 | 1,588 | in the folder |
| `short/shared.run013.shared.tsv` | 6,246 | 113 | in the folder |
| `short/shared.run013.shared_components.tsv` | 940 | 14 | in the folder |
| `short/shared.run013.shared_genes.tsv` | 33,554 | 526 | in the folder |
| `short/shared.run013.shared_introns.tsv` | 68,286 | 704 | in the folder |
| `short/shared.run013.shared_molecules.tsv` | 1,447 | 37 | in the folder |
| `short/shared.run013.shared_pairs.tsv` | 2,562 | 18 | in the folder |


## 10. Known limits

- **[read]** No truth. That two introns lost the same molecules does not say why, and that they lost different ones does not make either right. (the specification)
- **[read]** A molecule is a read group and a read name within one sample, as the genome stage has it. (the specification)
- **[read]** A loss set is of an informative intron that the first rule calls. A loss at an uncalled intron contributes nothing at that intron. The same molecule can still enter a loss set at another called intron. (the specification)
- **[read]** `kept_elsewhere` counts a lost molecule that still counts under the second rule at any other intron, called or not. (the specification)
- **[read]** The groups are made from the counts of run 016 for one pair of rules. Under another pair they are the same introns, and can be other sets. (the specification)
- **[read]** The draw is of the long reads and was made for an exploratory look. Its strata and their sizes estimate no frequency. The order of the draw is fixed beforehand, so sharing that it accepts is not sharing that no other choice of sites could avoid. (the specification)
- **[read]** Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did. (the specification)
- **[inferred]** The sentences of this report on the groups and the draw are made by a script from the tables. They say what the counts show, and nothing on why two introns share a molecule.

## 11. Files

In `docs/dev/run-reports/017/`: **[ran]**

| Path | What it is |
|---|---|
| `017-report.md` | This report |
| `long/shared.shared.tsv`, `.shared_introns.tsv`, `.shared_pairs.tsv`, `.shared_components.tsv`, `.shared_molecules.tsv`, `.shared_genes.tsv`, `.shared_groups.tsv`, `.shared_group_pairs.tsv`, `long/shared.draw.tsv`, `long/shared.draw_pairs.tsv` | Step A, part L: the ten tables, whole |
| `short/shared.run013.shared.tsv`, `.shared_introns.tsv`, `.shared_pairs.tsv`, `.shared_components.tsv`, `.shared_molecules.tsv`, `.shared_genes.tsv` | Step B, part S: the six tables, whole |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of any table of the two steps that is not in the folder |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, the sizes and checksums of every file that a step wrote, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package list of the environment |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

No BAM or SAM file and no records table is in the folder, and no table of it has a read name. The tables named `shared_molecules` hold counts of molecules by where they are lost, and no name of one. **[ran]**

The tables of the two steps that stay on scratch are 0 files, 0 bytes. `long/shared.shared_pairs.tsv` is under 5 MB and is in the folder whole, so `left-on-cluster.tsv` has its header and no other line: **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
