# Run report 013: the genome stage after the short-probe change, on the real reads

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026. Corrected the same day after the review of pull request 53: the text of step F on how the molecules of the changed rows count (section 10), with what section 5, points 14 to 16, lists. No job ran again, and no number of the run changed.
Specification: `docs/dev/run-specs/013-the-genome-stage-after-the-short-probe-change.md`

**Both parts ran, and every check of the specification passed.** Part S is the pairs of ISO1 at a probe of 10, and part L is the long reads of `A4xISO1_F1` at a probe of 50. Each part ran the genome stage with the code before the change and with the code after it, on the same inputs. **[ran]**

**This run measures no accuracy.** Nobody knows where these reads came from. A row that changes its category is not thereby right or wrong. Nothing was compared with the panel of Bai et al., no default was changed, and no setting was chosen from a table of this run. **[read]** (the specification)

**This run touched no read of Tan et al. and read no file of run 008.** **[ran]**

The code after the change: commit `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e` on `dev`, the merge of pull request 50, in a new clone. It holds the specification as revised after review (pull request 48) and run report 012 (pull request 49). The code before the change: commit `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`, in a second checkout made by `git worktree add`, outside the first. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

## 1. Anything surprising, and the results in short

**Nothing in this run is a surprise as the specification defines one.** Every check of steps A, B, C, D, E, and I passed, and no job ended early. **[ran]**

**One thing to look at, which the specification does not ask for.** In part S, the genome record of every one of the 37 changed rows has read bases aligned to between 19 and 107 bases of the intron, by its CIGAR. The rule after the change calls these rows `unclear`, and 22 molecules count as support through them. In the transcript records, 36 of the 37 rows are crossed by a deletion at the junction (section 12). I counted the bases of the intron with a script of my own, after the job (section 10). It describes records and is no measure of accuracy. **[ran]**

1. **Part S, a probe of 10: 37 of 100,269 rows change, all from `parent_with_intron` to `unclear`.** No other column differs. The rows are of 27 molecules at 3 introns of 2 genes. 22 of the molecules count as support after the change and did not before, at 2 introns that are called before and after. The other 5 counted already, through another row. **[ran]**

2. **No call changes in part S.** 184 introns of 134 genes are called before and after, and 179 introns of 129 genes on resolved molecules alone. No intron and no gene is gained or lost, and no intron loses a molecule. The junctions that meet the minimum are 370 of 495, as in run 010. **[ran]**

3. **Every changed row of part S is explained by one record.** `intron_aligned` is 1 in 23 of them, 5 in 1 of them, 7 in 13 of them, and `intron_skipped` is 0 in 36. **[ran]**

4. **Part L, a probe of 50: no row changes.** The rows before the change are those of run 009 byte for byte, and the three tables of the stage are the same before and after. 767 junctions of 1,501 meet the minimum, 351 introns and 219 genes are called, as in run 009. **[ran]**

5. **The control of step B gives the tables of run 010 byte for byte,** all three, with the code as it was just before the change. The evidence made again with today's code (step C) is that of run 010 byte for byte, and so are the genome records (step D). **[ran]**

6. **Step E passed all its checks:** the three input checks, one sample at both stages, and the commit after at both stages. **[ran]**

7. **Steps G and H ran,** since the three tables of step E differ from those of step B. **The molecules between genes (step G) are as run 010 reported them:** the summary has the same value for every key, and the table of introns differs in 2 rows, which are the two introns with more supporting molecules. **[ran]**

8. **The read bases at the junction (step H): every condition keeps the calls that part S of run report 012 gave it.** The introns and the genes that keep their call are the same introns and genes under every condition, compared as sets. What differs is the count of rows and molecules that count: 90,619 rows against 90,582, and 54,447 pairs of a molecule and an intron against 54,425. **[ran]**


This run measures no accuracy. A row that is now `unclear` counts as support because nothing is shown of it, and it is not thereby a read of a copy. **[read]** (the specification)


## 2. Code, tools, and environment

- `C`, the code after: commit `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector`, detached. **[ran]**
- `CB`, the code before: commit `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`, at `/scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector-before`, made in the setup job with `git -C $C worktree add $CB c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`. **[ran]**
- Both checkouts were clean before and after: `git status --porcelain` printed nothing for either in the setup job and after each of the three jobs (`provenance/environment/versions.txt`, and the `main.checkout-status.*` and `main.checkout-before-status.*` files of `provenance/run-logs/`, which are empty). **[ran]**
- `RETRODETECTOR_REVISION` was not set in the environment of any job: each job wrote `not set` as its first line. Every command of the package ran through `env -u RETRODETECTOR_REVISION`, as the specification gives it. **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16 as in run 010, and samtools 1.16.1 in an environment of its own. The package `retrodetector` is not installed: it ran from the two checkouts by `PYTHONPATH`. **[ran]**
- `samtools --version` says `samtools 1.16.1` and `Using htslib 1.21`, as in run 010, whose environment was made by the same command. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job, so no Python package of the home directory was used and no file was written into a checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit of C: 1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e
status of C: []
commit of CB: c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
status of CB: []
worktrees: /scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector         1e95db4 (detached HEAD);/scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector-before  c260bc5 (detached HEAD);
python: Python 3.12.16
retrodetector installed: no
samtools: samtools 1.16.1 Using htslib 1.21 
git: git version 2.47.3
time: time (GNU Time) 1.9
coreutils: sha256sum (GNU coreutils) 8.32
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 3. Commands, Slurm scripts, and jobs

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 15: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41720589 | `rd013_setup` | `provenance/scripts/setup.sbatch`: the two environments, the second checkout, and the versions | 2 | 8G | 2026-12-11T19:41:37 | 00:07:30 | COMPLETED, 0:0 | 2613936K | `g-c-1-7-23` |
| 41720590 | `rd013_checks` | `provenance/scripts/main.sbatch` with `STEPS="checks_L checks_S"`: the checksum checks of the inputs of both parts | 2 | 16G | 2026-12-11T19:49:38 | 00:00:54 | COMPLETED, 0:0 | 16775416K | `g-c-1-4-19` |
| 41720591 | `rd013_part_S` | `provenance/scripts/main.sbatch` with `STEPS="A B C D E F G H left_S"`: part S | 2 | 16G | 2026-12-11T19:50:38 | 00:13:13 | COMPLETED, 0:0 | 845796K | `g-c-1-4-19` |
| 41720592 | `rd013_part_L` | `provenance/scripts/main.sbatch` with `STEPS="need_L A I left_L"`: part L | 2 | 16G | 2026-12-11T19:50:38 | 00:02:03 | COMPLETED, 0:0 | 6589.50M | `g-c-1-6-21` |


`MaxRSS` of `sacct` is that of the whole batch step. The job of the checks did nothing but take checksums and count lines, and it shows the 16 GB that it asked for: I take it that the number holds the file cache of the job, since `sha256sum` keeps almost nothing in memory. The memory of a command is the number of `/usr/bin/time` in section 15. **[inferred]**

The job ids (`provenance/jobids.txt`): **[ran]**

```
setup=41720589
checks=41720590 (the checksum checks of the inputs of both parts)
part_S=41720591 (steps A to H)
part_L=41720592 (steps A and I)
```


Every command of the specification ran from one job script, `provenance/scripts/main.sbatch`, in the run directory `/scratch/rranallo-benavidez/retrodetector-work/run013/work`, which was new. `STEPS` names the steps that a job runs. The script was submitted three times: for the checks of the inputs, for part S (steps A to H), and for part L (steps A and I). The two parts waited for the job of the checks. **[ran]**

The script reads `provenance/scripts/common.sh` first, which sets `C`, `CB`, the names of the inputs, and the `PATH`: **[ran]**

```sh
# Run specification 013: settings shared by the job scripts. Sourced before the lines that the specification asks
# for, since those lines need C and CB. Written by the HPC agent. Nothing here changes an option of samtools, of the
# package, or of a script of the repository, and nothing here sets RETRODETECTOR_REVISION.
R=/scratch/rranallo-benavidez/retrodetector-work/run013
C=$R/RetroDetector
CB=$R/RetroDetector-before
W10=/scratch/rranallo-benavidez/retrodetector-work/run010/work
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
REP10=$C/docs/dev/run-reports/010
R6=/scratch/rranallo-benavidez/retrodetector-work/run006/work
JL=/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv
ROWS9=/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv
echo "RETRODETECTOR_REVISION in the environment of the job: ${RETRODETECTOR_REVISION-not set}" >&2
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} threads=$THREADS start=$(date -Is)" >&2
PS4='+ [$(date +%T)] '
set -x
```


`provenance/scripts/main.sbatch`, whole. The lines of the specification are between the two marks, and the commands of each step are in the function of that step: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd013_main
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run013/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run013/hpc/slurm/%x-%j.err
# Run specification 013. One script, and STEPS names the steps that a job runs:
#   the job of the checks    STEPS="checks_L checks_S"
#   the job of part S        STEPS="A B C D E F G H left_S"
#   the job of part L        STEPS="need_L A I left_L"
# The commands of each step are those of the specification. A command or a check that fails ends
# the job (set -e, and the exit of must_be), and no later step of that job runs.
# Added by the HPC agent, and nothing else:
#   - common.sh before the lines of the specification, since they need C and CB, and the cd to the
#     run directory, which is new
#   - /usr/bin/time -v around every samtools command and every python command that is a step of
#     its own, as the specification asks. The one-line python of revision_of is as given, without
#     it
#   - the standard error of each command of the package and of each script is kept in a file of
#     logs/ and printed
#   - a line in logs/ after each cmp that passed, and the lines that say which step starts
#   - checks_L writes whether the files of part L are those of their reports and does not end the
#     job, so that part S runs without them. need_L ends the job of part L when they are not
#   - step F: surprise.py reads what before_and_after.py wrote and prints whether there is a
#     surprise, as the specification defines one. The control on the same files runs when it
#     prints yes, and also when it cannot say
#   - step F: the first twenty changed rows, and the genome records of the reads of the first five
#   - steps G and H: the result of the three cmp is kept in logs/G.same.txt, and both steps are
#     left out only when it is "yes". An error of cmp counts as not equal
#   - left_S and left_L: path, size, line count, and SHA-256 of each file that stays on the cluster
# Two cores were asked for, since a pipe has two processes. No command has an option for threads.
source /scratch/rranallo-benavidez/retrodetector-work/run013/hpc/scripts/common.sh
mkdir -p $R/work
cd $R/work
# ---- the lines of the specification
set -euo pipefail
S=$C/docs/dev/run-specs/013
B=$C/docs/dev/benchmarks
BEFORE="env -u RETRODETECTOR_REVISION PYTHONPATH=$CB/src python -m retrodetector"
AFTER="env -u RETRODETECTOR_REVISION PYTHONPATH=$C/src python -m retrodetector"
REVISION_BEFORE=c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
REVISION_AFTER=$(git -C $C rev-parse HEAD)
revision_of() {  # the code revision, or the revision of the evidence stage, in a summary
    python -c 'import json, sys; print(json.load(open(sys.argv[1])).get(sys.argv[2]) or "none")' "$1" "$2"
}
must_be() {  # stop when a summary does not name the commit that wrote it
    if [ "$2" != "$3" ]; then
        echo "$1 names the revision $2, and it must be $3" >&2
        exit 1
    fi
}
mkdir -p control evidence genome compare short long
# ---- end of the lines of the specification
mkdir -p logs
STEPS=${STEPS:?name the steps}
JOB=${SLURM_JOB_ID:-none}
echo "threads $THREADS" > logs/main.threads.$JOB.txt
echo "STEPS=[$STEPS]"
which python samtools git; python --version; samtools --version | head -2

said() {  # the file with the standard error of a command: print it, and stop if the command failed
    local code=$1 file=$2
    cat $file >&2
    if [ $code -ne 0 ]; then
        echo "the command ended with status $code; its standard error is $file" >&2
        exit $code
    fi
}

expect() {  # manifest (path bytes lines sha256), path: the SHA-256 line for sha256sum -c
    awk -F '\t' -v path="$2" '$1 == path {print $4 "  " path}' $1
}

lines_must_be() {  # file, lines
    local found
    found=$(wc -l < $1)
    printf '%s\t%s\t%s\n' $1 "$found" $2
    if [ "$found" -ne $2 ]; then
        echo "$1 has $found lines, and the specification gives $2" >&2
        return 1
    fi
}

report_holds() {  # the files of a report in the checkout, against its files.sha256
    local n=$1 listed held
    (cd $C/docs/dev/run-reports/$n && sha256sum -c files.sha256) > logs/check.report$n.txt || true
    listed=$(wc -l < $C/docs/dev/run-reports/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt || true)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    [ "$listed" -eq "$held" ]
}

check_L() {  # the files of part L. Returns 1 when one is gone or differs
REP6=$C/docs/dev/run-reports/006
EL=$R6/evidence/ont_run001/ont_run001.junction_evidence.tsv
SL=$R6/evidence/ont_run001/ont_run001.junction_evidence.summary.json
report_holds 006 || return 1
report_holds 009 || return 1
{
expect $REP6/left-on-cluster.tsv $EL
expect $REP6/left-on-cluster.tsv $R6/genome/supporting.sam
awk -F '\t' -v full="$JL" '$1 == "legacy.junctions.tsv" {print $4 "  " full}' $C/docs/dev/run-reports/003/not-copied.tsv
expect $C/docs/dev/run-reports/009/left-on-cluster.tsv $ROWS9
# the summary of run 006: the digest of the specification, on scratch and in the checkout
echo "8def6e4d7cd0890cb14fcaf88a5531426450e5659b391c64a41d26d5f8898bec  $SL"
echo "8def6e4d7cd0890cb14fcaf88a5531426450e5659b391c64a41d26d5f8898bec  $REP6/evidence/ont_run001.junction_evidence.summary.json"
} > logs/inputs_L.expected.sha256
cat logs/inputs_L.expected.sha256
[ "$(wc -l < logs/inputs_L.expected.sha256)" -eq 6 ] || { echo "not all six files of part L have a line in a manifest" >&2; return 1; }
sha256sum -c logs/inputs_L.expected.sha256 | tee logs/check.inputs_L.txt || return 1
[ "$(grep -c ': OK$' logs/check.inputs_L.txt)" -eq 6 ] || return 1
cmp $SL $REP6/evidence/ont_run001.junction_evidence.summary.json || return 1
{ lines_must_be $EL 673273 && lines_must_be $R6/genome/supporting.sam 83467 && lines_must_be $ROWS9 673273; } | tee logs/check.lines_L.tsv || return 1
ls -l $EL $SL $R6/genome/supporting.sam $JL $ROWS9 > logs/inputs_L.ls.txt
}

step_checks_L() {
if check_L; then
    echo ok > logs/part_L.inputs.txt
else
    echo "a file of part L is gone or differs" > logs/part_L.inputs.txt
    echo "a file of part L is gone or differs: part L is left out" >&2
fi
cat logs/part_L.inputs.txt
}

step_need_L() {
if [ "$(cat logs/part_L.inputs.txt)" != ok ]; then
    echo "the files of part L were not all those of their reports: part L is left out" >&2
    exit 1
fi
}

step_checks_S() {
report_holds 010
report_holds 012
{
# the junction table of run 005, by the digest of the specification
echo "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1  $J"
# the seven files of W10 and genome/read_names.txt, by left-on-cluster.tsv of run report 010
for f in bam/transcripts.bam bam/genome.bam evidence/iso1/iso1.junction_evidence.tsv evidence/iso1/iso1.junction_support.tsv \
         genome/supporting.sam genome/iso1/iso1.genome_evidence.tsv compare/distances.tsv genome/read_names.txt; do
    expect $REP10/left-on-cluster.tsv $W10/$f
done
# the summary of run 010: the digest of the specification, on scratch and in the checkout
echo "fcef652e2be0a999e911255802c5fb75f7d9c25e0573572186ca7bdeee039927  $W10/evidence/iso1/iso1.junction_evidence.summary.json"
echo "fcef652e2be0a999e911255802c5fb75f7d9c25e0573572186ca7bdeee039927  $REP10/evidence/iso1/iso1.junction_evidence.summary.json"
} > logs/inputs_S.expected.sha256
cat logs/inputs_S.expected.sha256
if [ "$(wc -l < logs/inputs_S.expected.sha256)" -ne 11 ]; then
    echo "not all eleven files of part S have a line in a manifest" >&2
    exit 1
fi
# the digests that the specification writes out for the seven files are those of the manifest
cat > logs/inputs_S.of_the_specification.sha256 <<'DIGESTS'
977144d303c5b86daa47c6ab138b50288242d2fbdaa682adfa74aca7b4b43907  bam/transcripts.bam
a6fedf046a76b4969667d9e233497585dccd5cbdedbc98f73cdb0557c0fb9e34  bam/genome.bam
7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4  evidence/iso1/iso1.junction_evidence.tsv
08d502f17869a859ef442b6bd13ecbf10c8470c8860d1a470a50a02b60573bf6  evidence/iso1/iso1.junction_support.tsv
c8cbfeefd0d77040014bc8e0411b03bba367a99164394975b0afd0ab2be5518f  genome/supporting.sam
4418876260605c17432bca850d2f798b01eb5f408728b05338883e0ebabba843  genome/iso1/iso1.genome_evidence.tsv
2916fa5cb1eed13e5113ed90b773bc941ae65db3b62497def96e45d49342f781  compare/distances.tsv
DIGESTS
while read -r digest name; do
    grep -q "^$digest  $W10/$name\$" logs/inputs_S.expected.sha256 || { echo "the specification and the manifest of run report 010 give another SHA-256 for $name" >&2; exit 1; }
done < logs/inputs_S.of_the_specification.sha256
echo "the seven digests of the specification are those of left-on-cluster.tsv of run report 010" | tee logs/check.digests_S.txt
sha256sum -c logs/inputs_S.expected.sha256 | tee logs/check.inputs_S.txt
if [ "$(grep -c ': OK$' logs/check.inputs_S.txt)" -ne 11 ]; then
    echo "not all eleven files of part S were checked" >&2
    exit 1
fi
cmp $W10/evidence/iso1/iso1.junction_evidence.summary.json $REP10/evidence/iso1/iso1.junction_evidence.summary.json
{
lines_must_be $W10/evidence/iso1/iso1.junction_evidence.tsv 100270 &&
lines_must_be $W10/evidence/iso1/iso1.junction_support.tsv 2403 &&
lines_must_be $W10/genome/supporting.sam 107090 &&
lines_must_be $W10/genome/iso1/iso1.genome_evidence.tsv 100270 &&
lines_must_be $W10/compare/distances.tsv 99436
} | tee logs/check.lines_S.tsv
# the tables of the reports in the checkout that part S reads
grep -h 'genome/iso1/iso1.genome_support.tsv\|genome/iso1/iso1.genome_intron_support.tsv\|genome/iso1/iso1.genome_evidence.summary.json\|compare/between_genes' logs/check.report010.txt | tee logs/check.tables_read_S.txt
grep -h 'short/aligned' logs/check.report012.txt | tee -a logs/check.tables_read_S.txt
ls -l $J $W10/bam/transcripts.bam $W10/bam/genome.bam $W10/evidence/iso1/* $W10/genome/supporting.sam $W10/genome/read_names.txt \
    $W10/genome/iso1/iso1.genome_evidence.tsv $W10/compare/distances.tsv > logs/inputs_S.ls.txt
}

step_A() {
must_be "the checkout before" "$(git -C $CB rev-parse HEAD)" $REVISION_BEFORE
echo "after: $REVISION_AFTER"
for checkout in $CB $C; do
    if [ -n "$(git -C $checkout status --porcelain --untracked-files=no)" ]; then
        echo "$checkout has tracked files that differ from its commit" >&2
        exit 1
    fi
done
must_be "the code before" "$(/usr/bin/time -v -o logs/A.before.$JOB.time env -u RETRODETECTOR_REVISION PYTHONPATH=$CB/src python -c \
    "import os, retrodetector.genome_evidence as g; print(os.path.realpath(g.__file__), hasattr(g, 'LEAST_REACH'))")" \
    "$(cd $CB && pwd -P)/src/retrodetector/genome_evidence.py False"
must_be "the code after" "$(/usr/bin/time -v -o logs/A.after.$JOB.time env -u RETRODETECTOR_REVISION PYTHONPATH=$C/src python -c \
    "import os, retrodetector.genome_evidence as g; print(os.path.realpath(g.__file__), hasattr(g, 'LEAST_REACH'))")" \
    "$(cd $C && pwd -P)/src/retrodetector/genome_evidence.py True"
{ echo "before: $(git -C $CB rev-parse HEAD)"; echo "after: $REVISION_AFTER"; echo "step A passed"; } | tee logs/A.$JOB.txt
}

step_B() {
code=0
/usr/bin/time -v -o logs/B.genome_evidence.time \
$BEFORE genome-evidence --junctions $J \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv \
    --sam $W10/genome/supporting.sam --outdir control --prefix iso1 --probe 10 2> logs/B.genome_evidence.txt || code=$?
said $code logs/B.genome_evidence.txt
: > logs/B.cmp.txt
cmp control/iso1/iso1.genome_evidence.tsv $W10/genome/iso1/iso1.genome_evidence.tsv
echo "the same: control/iso1/iso1.genome_evidence.tsv and the rows of run 010 on scratch" | tee -a logs/B.cmp.txt
cmp control/iso1/iso1.genome_support.tsv $REP10/genome/iso1/iso1.genome_support.tsv
echo "the same: control/iso1/iso1.genome_support.tsv and the table of run report 010" | tee -a logs/B.cmp.txt
cmp control/iso1/iso1.genome_intron_support.tsv $REP10/genome/iso1/iso1.genome_intron_support.tsv
echo "the same: control/iso1/iso1.genome_intron_support.tsv and the table of run report 010" | tee -a logs/B.cmp.txt
must_be "the summary of the control" \
    "$(revision_of control/iso1/iso1.genome_evidence.summary.json code_revision)" $REVISION_BEFORE
echo "the summary of the control names $REVISION_BEFORE" | tee -a logs/B.cmp.txt
}

step_C() {
code=0
/usr/bin/time -v -o logs/C.samtools_view.time samtools view -h $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/C.junction_evidence.time $AFTER junction-evidence \
    --junctions $J --outdir evidence --prefix iso1 --sample iso1 2> logs/C.junction_evidence.txt || code=$?
said $code logs/C.junction_evidence.txt
: > logs/C.cmp.txt
cmp evidence/iso1/iso1.junction_evidence.tsv $W10/evidence/iso1/iso1.junction_evidence.tsv
echo "the same: evidence/iso1/iso1.junction_evidence.tsv and the table of run 010" | tee -a logs/C.cmp.txt
cmp evidence/iso1/iso1.junction_support.tsv $W10/evidence/iso1/iso1.junction_support.tsv
echo "the same: evidence/iso1/iso1.junction_support.tsv and the table of run 010" | tee -a logs/C.cmp.txt
must_be "the summary of the evidence" \
    "$(revision_of evidence/iso1/iso1.junction_evidence.summary.json code_revision)" $REVISION_AFTER
echo "the summary of the evidence names $REVISION_AFTER" | tee -a logs/C.cmp.txt
wc -l evidence/iso1/iso1.junction_evidence.tsv evidence/iso1/iso1.junction_support.tsv | tee logs/C.lines.txt
}

step_D() {
E=evidence/iso1/iso1.junction_evidence.tsv
: > logs/D.cmp.txt
cut -f3 $E | tail -n +2 | sort -u > genome/read_names.txt
cmp genome/read_names.txt $W10/genome/read_names.txt
echo "the same: genome/read_names.txt and the names of run 010" | tee -a logs/D.cmp.txt
/usr/bin/time -v -o logs/D.samtools_view.time samtools view -h -N genome/read_names.txt -o genome/supporting.sam $W10/bam/genome.bam
cmp <(grep -v '^@' genome/supporting.sam) $W10/genome/supporting.sam
echo "the same: the records of genome/supporting.sam and those of run 010" | tee -a logs/D.cmp.txt
grep -c '^@SQ' genome/supporting.sam | tee logs/D.sequences_in_the_header.txt
{ wc -l < genome/read_names.txt; grep -c '^@' genome/supporting.sam; grep -vc '^@' genome/supporting.sam; } | tr '\n' '\t' | tee logs/D.names_header_records.txt
}

step_E() {
E=evidence/iso1/iso1.junction_evidence.tsv
code=0
/usr/bin/time -v -o logs/E.genome_evidence.time \
$AFTER genome-evidence --junctions $J --evidence $E \
    --sam genome/supporting.sam --outdir genome --prefix iso1 --probe 10 --sample iso1 2> logs/E.genome_evidence.txt || code=$?
said $code logs/E.genome_evidence.txt
SUMMARY=genome/iso1/iso1.genome_evidence.summary.json
must_be "the summary of the genome stage" "$(revision_of $SUMMARY code_revision)" $REVISION_AFTER
must_be "the evidence that the genome stage read" \
    "$(revision_of $SUMMARY evidence_code_revision)" $REVISION_AFTER
/usr/bin/time -v -o logs/E.check.time python - <<'PY' | tee logs/E.check.txt
import json
found = json.load(open("genome/iso1/iso1.genome_evidence.summary.json"))
wanted = {
    "junction_table_check": "same_as_the_evidence",
    "evidence_table_check": "same_as_its_summary",
    "reference_check": "contigs_and_lengths_in_the_header",
    "sample": "iso1",
    "evidence_sample": "iso1",
    "junction_overhang": 10,
    "probe": 10,
}
wrong = {name: found.get(name) for name, value in wanted.items() if found.get(name) != value}
if wrong:
    raise SystemExit(f"the summary of the genome stage is not as asked: {wrong}")
print("the three checks passed, with one sample and the commit after at both stages")
PY
}

step_F() {
code=0
/usr/bin/time -v -o logs/F.before_and_after.time \
python $S/before_and_after.py \
    --before-rows control/iso1/iso1.genome_evidence.tsv \
    --after-rows genome/iso1/iso1.genome_evidence.tsv \
    --before-introns control/iso1/iso1.genome_intron_support.tsv \
    --after-introns genome/iso1/iso1.genome_intron_support.tsv \
    --out compare/rule 2> logs/F.before_and_after.txt || code=$?
said $code logs/F.before_and_after.txt
# is there a surprise, as the specification defines one? An error of the script counts as yes
python $R/hpc/scripts/surprise.py compare/rule > logs/F.surprise.txt 2> logs/F.surprise.err || echo "surprise: yes (surprise.py ended with an error)" >> logs/F.surprise.txt
cat logs/F.surprise.err >&2
cat logs/F.surprise.txt
if [ "$(tail -n 1 logs/F.surprise.txt)" != "surprise: no" ]; then
    code=0
    /usr/bin/time -v -o logs/F.control_after.genome_evidence.time \
    $AFTER genome-evidence --junctions $J \
        --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv \
        --sam $W10/genome/supporting.sam --outdir control_after --prefix iso1 --probe 10 2> logs/F.control_after.genome_evidence.txt || code=$?
    said $code logs/F.control_after.genome_evidence.txt
    code=0
    /usr/bin/time -v -o logs/F.control_after.before_and_after.time \
    python $S/before_and_after.py \
        --before-rows control/iso1/iso1.genome_evidence.tsv \
        --after-rows control_after/iso1/iso1.genome_evidence.tsv \
        --before-introns control/iso1/iso1.genome_intron_support.tsv \
        --after-introns control_after/iso1/iso1.genome_intron_support.tsv \
        --out compare/rule_on_the_same_files 2> logs/F.control_after.before_and_after.txt || code=$?
    said $code logs/F.control_after.before_and_after.txt
fi
# the first twenty changed rows, and the genome records of the reads of the first five
head -n 21 compare/rule.changed_rows.tsv > logs/F.first_twenty_changed_rows.tsv
python - <<'PY' > logs/F.names_of_the_first_five.txt
import csv
with open("logs/F.first_twenty_changed_rows.tsv", newline="") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))[:5]
names = []
for row in rows:
    if row["read_name"] not in names:
        names.append(row["read_name"])
print("\n".join(names))
PY
printf 'read_name\tflag\tcontig\tposition\tcigar\n' > logs/F.genome_records_of_the_first_five.tsv
awk -F '\t' 'NR == FNR {if ($1 != "") want[$1] = 1; next} !/^@/ && ($1 in want) {print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $6}' \
    logs/F.names_of_the_first_five.txt genome/supporting.sam >> logs/F.genome_records_of_the_first_five.tsv
cat logs/F.genome_records_of_the_first_five.tsv
}

step_G() {
E=evidence/iso1/iso1.junction_evidence.tsv
same=yes
for name in genome_evidence genome_support genome_intron_support; do
    cmp genome/iso1/iso1.$name.tsv control/iso1/iso1.$name.tsv || same=no
done 2>&1 | tee logs/G.cmp.txt
# the loop ran in a pipe, so its result is taken again here, in the shell of the job
same=yes
for name in genome_evidence genome_support genome_intron_support; do
    cmp -s genome/iso1/iso1.$name.tsv control/iso1/iso1.$name.tsv || same=no
done
echo "the three tables of step E equal those of step B: $same"
echo $same > logs/G.same.txt
if [ $same = yes ]; then
    echo "step G is left out: the three tables of step E equal those of step B"
    return 0
fi
L=$C/docs/dev/run-reports/001/result-files/Summary/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads
code=0
/usr/bin/time -v -o logs/G.between_genes.time \
python $B/between_genes.py compare --evidence $E \
    --rows genome/iso1/iso1.genome_evidence.tsv \
    --introns genome/iso1/iso1.genome_intron_support.tsv \
    --distances $W10/compare/distances.tsv \
    --legacy all=$L.numspannedjunctions.tsv \
    --legacy no_alternate=$L.no_alternate.numspannedjunctions.tsv \
    --legacy no_non_overlapping=$L.no_non_overlapping.numspannedjunctions.tsv \
    --out compare/between_genes 2> logs/G.between_genes.txt || code=$?
said $code logs/G.between_genes.txt
}

step_H() {
E=evidence/iso1/iso1.junction_evidence.tsv
# left out under the condition of step G and no other. Without the result of step G, it runs
if [ "$(cat logs/G.same.txt 2> /dev/null || echo no)" = yes ]; then
    echo "step H is left out: the three tables of step E equal those of step B"
    return 0
fi
code=0
/usr/bin/time -v -o logs/H.samtools_view.time samtools view $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/H.records.time python $B/aligned_at_junction.py records \
    --evidence $E --out short/records.tsv 2> logs/H.records.txt || code=$?
said $code logs/H.records.txt
wc -l < short/records.tsv | tee logs/H.lines.txt
code=0
/usr/bin/time -v -o logs/H.compare.time \
python $B/aligned_at_junction.py compare --records short/records.tsv \
    --rows genome/iso1/iso1.genome_evidence.tsv \
    --introns genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support genome/iso1/iso1.genome_support.tsv \
    --out short/aligned 2> logs/H.compare.txt || code=$?
said $code logs/H.compare.txt
}

step_I() {
EL=$R6/evidence/ont_run001/ont_run001.junction_evidence.tsv
for rule in before after; do
    if [ $rule = before ]; then run=$BEFORE; else run=$AFTER; fi
    code=0
    /usr/bin/time -v -o logs/I.genome_evidence.$rule.time \
    $run genome-evidence --junctions $JL --evidence $EL \
        --sam $R6/genome/supporting.sam --outdir long --prefix $rule --probe 50 2> logs/I.genome_evidence.$rule.txt || code=$?
    said $code logs/I.genome_evidence.$rule.txt
done
must_be "the long reads before" \
    "$(revision_of long/before/before.genome_evidence.summary.json code_revision)" $REVISION_BEFORE
must_be "the long reads after" \
    "$(revision_of long/after/after.genome_evidence.summary.json code_revision)" $REVISION_AFTER
if cmp long/before/before.genome_evidence.tsv $ROWS9; then
    echo "the rows before the change equal those of run 009"
else
    echo "the rows before the change differ from those of run 009" >&2
fi 2>&1 | tee logs/I.cmp.txt
code=0
/usr/bin/time -v -o logs/I.before_and_after.time \
python $S/before_and_after.py \
    --before-rows long/before/before.genome_evidence.tsv \
    --after-rows long/after/after.genome_evidence.tsv \
    --before-introns long/before/before.genome_intron_support.tsv \
    --after-introns long/after/after.genome_intron_support.tsv \
    --out long/rule 2> logs/I.before_and_after.txt || code=$?
said $code logs/I.before_and_after.txt
python $R/hpc/scripts/surprise.py long/rule > logs/I.surprise.txt 2> logs/I.surprise.err || echo "surprise: yes (surprise.py ended with an error)" >> logs/I.surprise.txt
cat logs/I.surprise.err >&2
cat logs/I.surprise.txt
head -n 21 long/rule.changed_rows.tsv > logs/I.first_twenty_changed_rows.tsv
}

sizes() {  # path, size, line count, and SHA-256 of every file under the folders that are named
    local f
    for f in $(find "$@" -type f | sort); do
        printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
    done
}

step_left_S() {
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes control evidence genome compare short $(ls -d control_after 2> /dev/null || true); } | tee logs/sizes_and_lines.S.tsv
set -x
}

step_left_L() {
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long; } | tee logs/sizes_and_lines.L.tsv
set -x
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/main.seconds.$JOB.txt; set -x
done
(cd $C && git status --porcelain) > logs/main.checkout-status.$JOB.txt
(cd $CB && git status --porcelain) > logs/main.checkout-before-status.$JOB.txt
set +x; date -Is; echo "MAIN_DONE steps: $STEPS"
```


How the three jobs and the setup job were submitted, from the login node: **[ran]**

```sh
S0=$(sbatch --parsable hpc/scripts/setup.sbatch)
K=$(sbatch --parsable --dependency=afterok:$S0 --kill-on-invalid-dep=yes --export=ALL,STEPS="checks_L checks_S" --job-name=rd013_checks hpc/scripts/main.sbatch)
PS=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes --export=ALL,STEPS="A B C D E F G H left_S" --job-name=rd013_part_S hpc/scripts/main.sbatch)
PL=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes --export=ALL,STEPS="need_L A I left_L" --job-name=rd013_part_L hpc/scripts/main.sbatch)
```

## 4. The checksum checks of the inputs

All checks ran in a job of their own, before any step. Part S and part L started only after that job had ended without an error. The job would have ended at the first check of part S that failed. A failed check of part L would have been written down, part L would have ended at its first step, and part S would have run. **[ran]**

The files of part S against their manifests (`provenance/run-logs/inputs_S.expected.sha256` and `check.inputs_S.txt`). The first is the junction table `J` by the digest of the specification, the next eight are the files of `W10` by `left-on-cluster.tsv` of run report 010, and the last two are the summary of the evidence of run 010, on scratch and in the checkout, by the digest of the specification: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/transcripts.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/genome.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_support.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/supporting.sam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/compare/distances.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/read_names.txt: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.summary.json: OK
/scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector/docs/dev/run-reports/010/evidence/iso1/iso1.junction_evidence.summary.json: OK
```

The job wrote: "the seven digests of the specification are those of left-on-cluster.tsv of run report 010". `cmp` found the summary on scratch and the one in the checkout the same. **[ran]**

The line counts of part S that the specification gives (`check.lines_S.tsv`: the file, its lines, and the lines of the specification): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv	100270	100270
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_support.tsv	2403	2403
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/supporting.sam	107090	107090
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv	100270	100270
/scratch/rranallo-benavidez/retrodetector-work/run010/work/compare/distances.tsv	99436	99436
```

The files of part L against their manifests (`inputs_L.expected.sha256` and `check.inputs_L.txt`): the evidence and the genome records of run 006 by `left-on-cluster.tsv` of run report 006, `JL` by `not-copied.tsv` of run report 003, `ROWS9` by `left-on-cluster.tsv` of run report 009, and the summary of the evidence of run 006, on scratch and in the checkout, by the digest of the specification: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam: OK
/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.summary.json: OK
/scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector/docs/dev/run-reports/006/evidence/ont_run001.junction_evidence.summary.json: OK
```

The line counts of part L (`check.lines_L.tsv`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv	673273	673273
/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam	83467	83467
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv	673273	673273
```

The result that the job of the checks wrote for part L (`part_L.inputs.txt`) is `ok`, so part L ran. **[ran]**

The reports in the checkout that this run reads, each against its own `files.sha256` (`check.reports.txt`): **[ran]**

```
report 006: 128 files listed, 128 hold
report 009: 121 files listed, 121 hold
report 010: 113 files listed, 113 hold
report 012: 80 files listed, 80 hold
```

Among them, the tables that part S reads from the reports of runs 010 and 012 (`check.tables_read_S.txt`): **[ran]**

```
compare/between_genes.gene_pairs.tsv: OK
compare/between_genes.introns.tsv: OK
compare/between_genes.legacy.tsv: OK
compare/between_genes.summary.json: OK
genome/iso1/iso1.genome_evidence.summary.json: OK
genome/iso1/iso1.genome_intron_support.tsv: OK
genome/iso1/iso1.genome_support.tsv: OK
short/aligned.conditions.tsv: OK
short/aligned.introns.tsv: OK
short/aligned.junctions.tsv: OK
short/aligned.kinds.tsv: OK
short/aligned.summary.json: OK
```


No input was missing, and none differs. The files of runs 001 and 003 go from scratch on or after Friday 8 January 2027, and those of runs 006, 009, and 010 on or after 15 January, as the specification says. This run started on 11 December 2026. **[read]** (the specification)

## 5. Deviations from the specification, and additions

1. **[ran]** **Three jobs, and not one.** The specification speaks of the job. I ran the checks of the inputs as one job, part S as a second, and part L as a third, from one script. A check that fails in part S then ends part S alone, as the specification words it ("stop part S"), and part L does not wait for the nine minutes of step C. Step A ran in both jobs, and passed in both.
2. **[ran]** **`/usr/bin/time -v` is around every `samtools` command and every `python` command that is a step of its own,** as section 15 lists them. It is not around the one-line `python -c` of `revision_of`, which I left as the specification gives it, nor around my own `surprise.py` and the few lines of Python that list the read names of the first five changed rows.
3. **[ran]** **`surprise.py` decides whether the control on the same files of step F runs.** The specification says when it runs: a changed row that is not `parent_with_intron` to `unclear`, a column other than `category` that differs, or an intron that loses a call or a molecule. The script reads `compare/rule.summary.json` and `compare/rule.introns.tsv` and prints `surprise: yes` or `surprise: no`. The control would also have run if the script had ended with an error. It printed `no`, so the control was left out.
4. **[ran]** **Steps G and H: the three `cmp` ran twice.** The first time their output went to `logs/G.cmp.txt`, and the second time, without output, the job took the result. An error of `cmp` counts as not equal. The result was `no` both times, and both steps ran.
5. **[ran]** **Step F, the genome records of the first five rows** are taken from `genome/supporting.sam` by `awk`, by read name: read name, flag, contig, position, and CIGAR.
6. **[ran]** **An addition after the jobs: `intron_bases_of_changed_rows.py`.** I ran it from the login node on `compare/rule.changed_rows.tsv` and `genome/supporting.sam` of this run. It counts, from the CIGAR of the genome record of each changed row, the bases of the intron to which a read base is aligned (section 10). The specification does not ask for it. It reads no sequence of a read, changes no file of the run, and wrote one table into `logs/`. After the review I revised it to take a record by its number and to check the read group, the read name, and the mate. I ran the revised script and compared its table with the first by `cmp`: the same, byte for byte. The script in the folder is the revised one.
7. **[ran]** **A second addition: the transcript records of the changed rows.** The script of this report takes the lines of `short/records.tsv` that belong to the changed rows and counts them by `crossed_by` (section 12).
8. **[ran]** **`short/records.tsv` was compared with that of run 012 by its SHA-256 alone,** from `left-on-cluster.tsv` of run report 012 in the checkout. I read no file of the work directory of run 012, which is not among the directories that this run may read.
9. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The two checkouts, the two environments, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run013/`, as in the runs before. Everything that a step wrote is under `work/`.
10. **[ran]** **What I read outside the directories of rule 5.** To write the job scripts I read my own job scripts and report scripts of runs 010 and 012 (their `hpc/` folders, which are no work directories). Before the jobs I ran `python -m retrodetector junction-evidence --help` once from the checkout after, on the login node, with the Python of the login node (3.12.13) and `PYTHONDONTWRITEBYTECODE=1`, to see that the stage has `--sample`. It wrote nothing.
11. **[ran]** **The standard error of each command** of the package and of each script of the repository is kept in a file of `logs/` and printed, and after each `cmp` that passed the job wrote a line into `logs/`. These are additions.
12. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.
13. **[ran]** **`compare/rule.changed_rows.tsv` is in the folder,** as point 4 of the deliverables asks: it has 8,217 bytes. It is a table of rows with read names, 37 of them. `long/rule.changed_rows.tsv` is in the folder too, with its header and no row.
14. **[ran]** **Corrected after the review of pull request 53: step F.** The first version said that a `parent_with_intron` row of the other mate keeps a molecule from counting. The package does the opposite: one row that counts is enough. Section 10 now says so, counts the 27 molecules from the two row tables (22 newly count, 5 counted already), and gives the three rows at the third intron. Point 1 of section 1 has the same numbers. For that the script of this report reads the two row tables of part S, which it did not read before.
15. **[ran]** **Also after the review: sets, and not counts.** The script of this report now compares the introns and the genes that are called as sets: before against after and against the report of run 010 or 009 (sections 10 and 13), and under each condition of step H against run 012 (section 12). For step H it reads `short/aligned.introns.tsv` of this run. It also calls one function of the package, `intron_bases_needed`, from the checkout after, with three intron lengths (section 10).
16. **[ran]** **A folder of bytecode was written into the checkout after, and removed.** When I first tried the call of point 15 from the login node, Python wrote `src/retrodetector/__pycache__/` into the checkout after: `python -I` does not read `PYTHONDONTWRITEBYTECODE`. The folder is ignored by the repository, no tracked file changed, and `git status --porcelain` printed nothing. I removed the folder, and the script now sets `sys.dont_write_bytecode`. This was after all jobs had ended.

## 6. Step A: the two revisions

What step A wrote in the job of part S and in the job of part L (`provenance/run-logs/A.41720591.txt` and `A.41720592.txt`): **[ran]**

```
before: c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
after: 1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e
step A passed
before: c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
after: 1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e
step A passed
```

The commit after is `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e`. The step passed in both jobs: the checkout before is at `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`, no tracked file of either checkout differs from its commit, the code before has no `LEAST_REACH` and is read from the checkout before, and the code after has it and is read from the checkout after. **[ran]**

Each job wrote `RETRODETECTOR_REVISION in the environment of the job: not set` as its first line (`provenance/slurm/`). **[ran]**


## 7. Step B, part S: the control, the rule before the change on the files of run 010

The lines that the command printed (`provenance/run-logs/B.genome_evidence.txt`): **[ran]**

```
Looked up 100269 evidence rows of 51509 molecules in 75553 genome alignment records. 7251 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 370, of 495 before. 363 of them meet it with the molecules that are shown to lack the intron there.
Warning: 10 of 51509 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
```

The three comparisons and the revision (`B.cmp.txt`; the job writes a line only after the `cmp` or the check before it passed): **[ran]**

```
the same: control/iso1/iso1.genome_evidence.tsv and the rows of run 010 on scratch
the same: control/iso1/iso1.genome_support.tsv and the table of run report 010
the same: control/iso1/iso1.genome_intron_support.tsv and the table of run report 010
the summary of the control names c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
```

The rows of the control by category, beside the numbers that the specification expects: **[ran]**

| Category | Rows of the control | Expected |  |
|---|---:|---:|---|
| `elsewhere` | 85,668 | 85,668 | the same |
| `parent_without_intron` | 1,147 | 1,147 | the same |
| `unclear` | 353 | 353 | the same |
| `not_aligned` | 3,414 | 3,414 | the same |
| `parent_with_intron` | 9,687 | 9,687 | the same |

The summary of the control says `not_verified` for the junction table, `not_verified` for the evidence table, and `not_verified_no_header` for the reference, as the specification says it would. **[ran]**

`control/iso1/iso1.genome_evidence.summary.json`, whole: **[ran]**

```json
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv",
  "evidence_table": "/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv",
  "probe": 10,
  "slack": 10,
  "min_support": 10,
  "count_uninformative_junctions": false,
  "max_insertions": 10,
  "max_insertions_from": "evidence summary",
  "junction_table_sha256": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
  "evidence_table_sha256": "7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4",
  "junction_overhang": 10,
  "junction_table_check": "not_verified",
  "evidence_table_check": "not_verified",
  "reference_check": "not_verified_no_header",
  "genome_header_sequences": 0,
  "sample": "",
  "code_revision": "c260bc5bf72b7ce9630b32dddfce1e7551d23cd8",
  "evidence_sample": null,
  "evidence_code_revision": null,
  "rows_table_sha256": "4418876260605c17432bca850d2f798b01eb5f408728b05338883e0ebabba843",
  "support_table_sha256": "0620ea8a8e99e7757d41075a95694fa40f7c7432876ec7b00e7435784be49dd4",
  "intron_support_table_sha256": "7ee04947c35eb86a1bd87361bb07dc56a4fc79cfcd11cc1bbe5f467a881ba897",
  "reads_by_read_group": {
    "SRR10728584": {
      "reads": 72221,
      "with_a_genome_record_used": 72205,
      "with_unmapped_records_only": 0,
      "without_a_genome_record": 16
    }
  },
  "evidence_rows": 100269,
  "evidence_rows_without_read_name": 0,
  "molecules": 51509,
  "genome_records": 107090,
  "genome_records_unmapped": 0,
  "genome_records_unmapped_of_these_reads": 0,
  "genome_records_secondary": 0,
  "genome_records_of_other_reads": 31537,
  "genome_records_of_another_length": 0,
  "genome_records_used": 75553,
  "molecules_with_a_genome_record": 51499,
  "rows_by_category": {
    "elsewhere": 85668,
    "parent_without_intron": 1147,
    "unclear": 353,
    "not_aligned": 3414,
    "parent_with_intron": 9687
  },
  "rows_explained_by_one_record": 95535,
  "rows_explained_by_two_records": 1269,
  "rows_with_two_records_that_do_not_fit": 51,
  "rows_with_explanations_that_disagree": 0,
  "rows_with_too_many_records": 0,
  "molecule_junctions_by_category": {
    "elsewhere": 62729,
    "parent_without_intron": 927,
    "unclear": 269,
    "not_aligned": 2560,
    "parent_with_intron": 7251
  },
  "junctions_with_support_before": 2402,
  "junctions_meeting_min_support_before": 495,
  "junctions_meeting_min_support": 370,
  "junctions_no_longer_meeting_min_support": 125,
  "junctions_meeting_min_support_on_resolved_molecules": 363,
  "genes_meeting_min_support_before": 179,
  "genes_meeting_min_support": 125,
  "introns_with_support_before": 1018,
  "introns_of_several_transcripts": 507,
  "introns_meeting_min_support_before": 240,
  "introns_meeting_min_support": 184,
  "introns_meeting_min_support_on_resolved_molecules": 179,
  "introns_meeting_min_support_with_no_junction_that_does": 9,
  "introns_not_meeting_min_support_with_a_junction_that_does": 0,
  "genes_meeting_min_support_by_an_intron": 134
}
```


## 8. Step C, part S: the evidence, made again with today's code

The line that the command printed (`provenance/run-logs/C.junction_evidence.txt`): **[ran]**

```
Read 87315431 alignment records. 99435 records from 51509 molecules cross a junction. Junctions with at least 10 supporting molecules: 495, in 179 genes.
```

The two comparisons and the revision (`C.cmp.txt`): **[ran]**

```
the same: evidence/iso1/iso1.junction_evidence.tsv and the table of run 010
the same: evidence/iso1/iso1.junction_support.tsv and the table of run 010
the summary of the evidence names 1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e
```

**Both tables are those of run 010 byte for byte.** `evidence/iso1/iso1.junction_evidence.tsv` has 100,270 lines, which is 100,269 rows of data, and `evidence/iso1/iso1.junction_support.tsv` has 2,403 lines, which is 2,402 rows. **[ran]**

`evidence/iso1/iso1.junction_evidence.summary.json`, whole: **[ran]**

```json
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv",
  "junction_table_sha256": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
  "evidence_table_sha256": "7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4",
  "support_table_sha256": "08d502f17869a859ef442b6bd13ecbf10c8470c8860d1a470a50a02b60573bf6",
  "sample": "iso1",
  "code_revision": "1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e",
  "junction_overhang": 10,
  "max_insertions": 10,
  "min_support": 10,
  "transcripts_in_junction_table": 29234,
  "header_references": 29234,
  "header_references_in_junction_table": 29234,
  "alignment_records": 87315431,
  "records_unmapped": 0,
  "records_on_references_in_junction_table": 87315431,
  "records_on_references_not_in_junction_table": 0,
  "supporting_records": 99435,
  "supporting_records_without_read_name": 0,
  "evidence_rows": 100269,
  "supporting_molecules": 51509,
  "junctions_with_support": 2402,
  "junctions_meeting_min_support": 495,
  "transcripts_meeting_min_support": 387,
  "genes_meeting_min_support": 179,
  "count_uninformative_junctions": false,
  "junctions_in_junction_table": 154743,
  "uninformative_junctions_in_junction_table": 0,
  "junctions_with_unknown_intron_length": 0,
  "uninformative_junctions_with_support": 0,
  "uninformative_junctions_reaching_min_support": 0,
  "supporting_records_by_origin": {
    "primary": 39902,
    "supplementary": 59533
  }
}
```

Beside the summary of run 010 (`docs/dev/run-reports/010/evidence/iso1/iso1.junction_evidence.summary.json`): the keys that are new are `junction_table_sha256`, `evidence_table_sha256`, `support_table_sha256`, `sample`, `code_revision`. No key that both have has another value. **[ran]**


## 9. Step D and step E, part S: the genome records with their header, and the rule after the change

### Step D

The two comparisons (`provenance/run-logs/D.cmp.txt`): **[ran]**

```
the same: genome/read_names.txt and the names of run 010
the same: the records of genome/supporting.sam and those of run 010
```

The three results: `genome/read_names.txt` is that of run 010 (51,509 names). The records of `genome/supporting.sam` without the header are those of run 010, 107,090 of them. The last command printed 1,870, the sequences in the header. The header has 1,874 lines in all. **[ran]**


### Step E

The lines that the command printed (`provenance/run-logs/E.genome_evidence.txt`): **[ran]**

```
Looked up 100269 evidence rows of 51509 molecules in 75553 genome alignment records. 7229 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 370, of 495 before. 363 of them meet it with the molecules that are shown to lack the intron there.
Warning: 10 of 51509 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
```

The line that the check of the summary printed (`E.check.txt`): **[ran]**

```
the three checks passed, with one sample and the commit after at both stages
```

The two `must_be` lines before it passed: `code_revision` and `evidence_code_revision` of the summary are both `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e`, the commit of the checkout after. **[ran]**

`genome/iso1/iso1.genome_evidence.summary.json`, whole: **[ran]**

```json
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv",
  "evidence_table": "evidence/iso1/iso1.junction_evidence.tsv",
  "probe": 10,
  "slack": 10,
  "min_support": 10,
  "count_uninformative_junctions": false,
  "max_insertions": 10,
  "max_insertions_from": "evidence summary",
  "junction_table_sha256": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
  "evidence_table_sha256": "7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4",
  "junction_overhang": 10,
  "junction_table_check": "same_as_the_evidence",
  "evidence_table_check": "same_as_its_summary",
  "reference_check": "contigs_and_lengths_in_the_header",
  "genome_header_sequences": 1870,
  "sample": "iso1",
  "code_revision": "1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e",
  "evidence_sample": "iso1",
  "evidence_code_revision": "1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e",
  "rows_table_sha256": "0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b",
  "support_table_sha256": "bca9d899cc64992b28c38f961bbe41bcbd53b1800d362c9a362919285c138f43",
  "intron_support_table_sha256": "c498a668ce620830b8fa72a77df44868e859532216cedea16ac2d40ba8b0b99c",
  "reads_by_read_group": {
    "SRR10728584": {
      "reads": 72221,
      "with_a_genome_record_used": 72205,
      "with_unmapped_records_only": 0,
      "without_a_genome_record": 16
    }
  },
  "evidence_rows": 100269,
  "evidence_rows_without_read_name": 0,
  "molecules": 51509,
  "genome_records": 107090,
  "genome_records_unmapped": 0,
  "genome_records_unmapped_of_these_reads": 0,
  "genome_records_secondary": 0,
  "genome_records_of_other_reads": 31537,
  "genome_records_of_another_length": 0,
  "genome_records_used": 75553,
  "molecules_with_a_genome_record": 51499,
  "rows_by_category": {
    "elsewhere": 85668,
    "parent_without_intron": 1147,
    "unclear": 390,
    "not_aligned": 3414,
    "parent_with_intron": 9650
  },
  "rows_explained_by_one_record": 95535,
  "rows_explained_by_two_records": 1269,
  "rows_with_two_records_that_do_not_fit": 51,
  "rows_with_explanations_that_disagree": 0,
  "rows_with_too_many_records": 0,
  "molecule_junctions_by_category": {
    "elsewhere": 62729,
    "parent_without_intron": 927,
    "unclear": 291,
    "not_aligned": 2560,
    "parent_with_intron": 7229
  },
  "junctions_with_support_before": 2402,
  "junctions_meeting_min_support_before": 495,
  "junctions_meeting_min_support": 370,
  "junctions_no_longer_meeting_min_support": 125,
  "junctions_meeting_min_support_on_resolved_molecules": 363,
  "genes_meeting_min_support_before": 179,
  "genes_meeting_min_support": 125,
  "introns_with_support_before": 1018,
  "introns_of_several_transcripts": 507,
  "introns_meeting_min_support_before": 240,
  "introns_meeting_min_support": 184,
  "introns_meeting_min_support_on_resolved_molecules": 179,
  "introns_meeting_min_support_with_no_junction_that_does": 9,
  "introns_not_meeting_min_support_with_a_junction_that_does": 0,
  "genes_meeting_min_support_by_an_intron": 134
}
```

What step E of run 010 stated, with the number of run 010 beside each (`docs/dev/run-reports/010/genome/iso1/iso1.genome_evidence.summary.json`). The genome records and the molecules: **[ran]**

|  | This run, after the change | Run 010 |  |
|---|---:|---:|---|
| Genome records read (`genome/supporting.sam`) | 107,090 | 107,090 | the same |
| Used | 75,553 | 75,553 | the same |
| Secondary | 0 | 0 | the same |
| Of other reads | 31,537 | 31,537 | the same |
| Of another length | 0 | 0 | the same |
| Unmapped | 0 | 0 | the same |
| Molecules | 51,509 | 51,509 | the same |
| Molecules with a genome record | 51,499 | 51,499 | the same |

The rows and the pairs of a molecule and a junction, by category: **[ran]**

| Category | Rows, this run | Rows, run 010 | Difference | Pairs of a molecule and a junction, this run | Pairs, run 010 | Difference |
|---|---:|---:|---:|---:|---:|---:|
| `elsewhere` | 85,668 | 85,668 | 0 | 62,729 | 62,729 | 0 |
| `parent_without_intron` | 1,147 | 1,147 | 0 | 927 | 927 | 0 |
| `unclear` | 390 | 353 | 37 | 291 | 269 | 22 |
| `not_aligned` | 3,414 | 3,414 | 0 | 2,560 | 2,560 | 0 |
| `parent_with_intron` | 9,650 | 9,687 | -37 | 7,229 | 7,251 | -22 |
| All | 100,269 | 100,269 | 0 | 73,736 | 73,736 | 0 |

What meets the minimum of ten molecules. The summary has no count of genes by an intron before the stage or on resolved molecules, so those two are counted from `genome/iso1/iso1.genome_intron_support.tsv`, as in run report 010: **[ran]**

|  | This run, after the change | Run 010 |  |
|---|---:|---:|---|
| Junctions with support before the stage | 2,402 | 2,402 | the same |
| Junctions that meet the minimum before | 495 | 495 | the same |
| Junctions that meet it after | 370 | 370 | the same |
| Junctions that meet it on resolved molecules alone | 363 | 363 | the same |
| Junctions that no longer meet it | 125 | 125 | the same |
| Introns with support before | 1,018 | 1,018 | the same |
| Introns that meet the minimum before | 240 | 240 | the same |
| Introns that meet it after | 184 | 184 | the same |
| Introns that meet it on resolved molecules alone | 179 | 179 | the same |
| Genes that meet the minimum before, by a junction | 179 | 179 | the same |
| Genes that meet it after, by a junction | 125 | 125 | the same |
| Genes that meet it after, by an intron | 134 | 134 | the same |
| Genes that meet it before, by an intron (counted from the table of introns) | 187 | 187 | the same |
| Genes that meet it on resolved molecules alone, by an intron (counted from the table of introns) | 129 | 129 | the same |

`reads_by_read_group` of this run. The summary of run 010 was written before the stage had this count, so it has none. The summary of the control of step B has it, with the same four numbers: **[ran]**

| Read group | Reads | With a genome record used | With unmapped records only | Without a genome record |
|---|---:|---:|---:|---:|
| `SRR10728584` | 72,221 | 72,205 | 0 | 16 |


## 10. Step F, part S: before and after, row by row

The line that the script printed (`provenance/run-logs/F.before_and_after.txt`): **[ran]**

```
100269 rows, 37 with another category. Introns called: 184 before and 184 after, 0 gained and 0 lost.
```

`compare/rule.summary.json`, whole: **[ran]**

```json
{
  "rows": 100269,
  "rows_whose_category_changed": 37,
  "rows_by_change": {
    "parent_with_intron to unclear": 37
  },
  "columns_only_before": [],
  "columns_only_after": [],
  "columns_that_differ": {
    "category": 37
  },
  "introns": 1018,
  "introns_with_another_count_or_call": 2,
  "call": {
    "introns_called_before": 184,
    "introns_called_after": 184,
    "introns_gained": 0,
    "introns_lost": 0,
    "genes_called_before": 134,
    "genes_called_after": 134,
    "genes_gained": [],
    "genes_lost": []
  },
  "resolved_call": {
    "introns_called_before": 179,
    "introns_called_after": 179,
    "introns_gained": 0,
    "introns_lost": 0,
    "genes_called_before": 129,
    "genes_called_after": 129,
    "genes_gained": [],
    "genes_lost": []
  }
}
```

`compare/rule.categories.tsv`, whole: **[ran]**

| `category_before` | `category_after` | `rows` |
|---|---|---|
| elsewhere | elsewhere | 85668 |
| not_aligned | not_aligned | 3414 |
| parent_with_intron | parent_with_intron | 9650 |
| parent_with_intron | unclear | 37 |
| parent_without_intron | parent_without_intron | 1147 |
| unclear | unclear | 353 |

`compare/rule.columns.tsv`, whole: **[ran]**

| `column` | `rows_that_differ` |
|---|---|
| record_number | 0 |
| read_group | 0 |
| read_name | 0 |
| mate | 0 |
| gene_id | 0 |
| transcript_id | 0 |
| junction_index | 0 |
| junction_position | 0 |
| read_base_before | 0 |
| read_base_after | 0 |
| contig | 0 |
| intron_start | 0 |
| intron_end | 0 |
| probe_before | 0 |
| probe_after | 0 |
| genome_before | 0 |
| genome_after | 0 |
| extra | 0 |
| records | 0 |
| record_before | 0 |
| record_after | 0 |
| taken_together | 0 |
| intron_aligned | 0 |
| intron_skipped | 0 |
| explanations | 0 |
| category | 37 |

`compare/rule.introns.tsv`, whole: **[ran]**

| `gene_id` | `contig` | `intron_start` | `intron_end` | `supporting_molecules_before` | `supporting_molecules_after` | `resolved_molecules_before` | `resolved_molecules_after` | `unclear_before` | `unclear_after` | `parent_with_intron_before` | `parent_with_intron_after` | `call` | `resolved_call` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Dmel_CG32580 | NC_004354.4 | 16019348 | 16019639 | 1328 | 1340 | 1328 | 1328 | 0 | 12 | 15 | 3 | called_in_both | called_in_both |
| Dmel_CG32602 | NC_004354.4 | 14282191 | 14282248 | 585 | 595 | 585 | 585 | 0 | 10 | 14 | 4 | called_in_both | called_in_both |

**The rows whose category changed:** 37 of 100,269, by the category before and after: `parent_with_intron` to `unclear` 37. The only column that differs is `category`. The two tables have the same columns. **[ran]**

**The introns and the genes that are called, before and after** (from the summary of the comparison): **[ran]**

| By | Introns before | Introns after | Gained | Lost | Genes before | Genes after | Gained | Lost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `meets_min_support` | 184 | 184 | 0 | 0 | 134 | 134 | 0 | 0 |
| `resolved_meets_min_support` | 179 | 179 | 0 | 0 | 129 | 129 | 0 | 0 |

**The genes gained and lost, by name:** none, by either column. **[ran]**

**The introns and the genes that are called were compared as sets, and not by their counts alone.** I read the two tables of introns that the stage wrote, before and after, and took an intron by its gene, contig, start, and end: by `meets_min_support`, the 184 introns before and the 184 after are the same introns, and the 134 genes before and the 134 after are the same genes. The table of run report 010 calls the same introns and genes; by `resolved_meets_min_support`, the 179 introns before and the 179 after are the same introns, and the 129 genes before and the 129 after are the same genes. The table of run report 010 calls the same introns and genes. **[ran]**

**The introns with another count and the same call:** 2 of the 1,018 introns (`compare/rule.introns.tsv`, above). 2 introns have another count or call in all. **[ran]**

**The changed rows by the records that explain them** (`records` in `compare/rule.changed_rows.tsv`): 37 by 1 record. **[ran]**

The values of `intron_aligned` and `intron_skipped` that the changed rows have, with the length of the intron (`intron_end` less `intron_start`, plus one): **[ran]**

| `intron_aligned` | `intron_skipped` | Rows | Length of the intron |
|---:|---:|---:|---|
| 1 | 0 | 23 | 292 |
| 5 | 1 | 1 | 73 |
| 7 | 0 | 13 | 58 |

**Where the changed rows are.** The 37 rows are of 27 molecules, at 3 introns of 2 genes, all on one contig. For each intron, the changed rows, their molecules, and the counts of the intron before and after (from the two tables of introns): **[ran]**

| Gene | Contig | Intron start | Intron end | Changed rows | Their molecules | Supporting molecules | `parent_with_intron` | `unclear` | Resolved molecules |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Dmel_CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | 23 | 13 | 1,328 to 1,340 | 15 to 3 | 0 to 12 | 1,328 to 1,328 |
| `Dmel_CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | 13 | 13 | 585 to 595 | 14 to 4 | 0 to 10 | 585 to 585 |
| `Dmel_CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 1 | 1 | 1,429 to 1,429 | 33 to 33 | 0 to 0 | 1,414 to 1,414 |

**How the molecules of the changed rows count.** The 37 changed rows are of 27 molecules. 22 of them count as support after the change and did not before, at 2 introns. The other 5 counted already before the change, through another row of theirs at the intron, and count after it as before. **[ran]** (the two row tables, `control/iso1/iso1.genome_evidence.tsv` and `genome/iso1/iso1.genome_evidence.tsv`, which stay on the cluster)

The package ranks the categories, and `parent_with_intron` is the last of them. It keeps the best rank over the rows of a molecule at the intron, and leaves out only the molecules that end in `parent_with_intron`. One row that counts is enough: a `parent_with_intron` row of the other mate does not keep a molecule from counting. **[read]** (`src/retrodetector/genome_evidence.py`: `CATEGORIES`, and "one row that counts is enough, and a molecule is `parent_with_intron` only when every row of it for that junction is")

**The subtraction, from the table above alone:** the three introns, in the order of the table, have 13, 13, 1 molecules with a changed row, and their support differs by +12, +10, 0. So 1, 3, 1 of the molecules, 5 in all, counted already before the change. **[inferred]** The count from the row tables agrees: the category of the molecule at the intron, before and after, is `parent_with_intron` and `unclear` for 22 molecules, and `elsewhere` and `elsewhere` for 5. **[ran]**

**An example: the molecule at the third intron,** `Dmel_CG32602`, 14,283,932 to 14,284,004. The read pair `SRR10728584.36430362` has three rows there, of three records of the alignment to the transcripts: **[ran]**

| `record_number` | Mate | `intron_aligned` | `intron_skipped` | Category before | Category after |
|---:|---:|---:|---:|---|---|
| 77501104 | 1 | 5 | 1 | `parent_with_intron` | `unclear` |
| 77501132 | 1 | 0 | 0 | `elsewhere` | `elsewhere` |
| 77501185 | 2 | 22 | 0 | `parent_with_intron` | `parent_with_intron` |

Record 77501132 is `elsewhere` before and after, and that row counts. So the molecule counted before the change and counts after it, the support of the intron is the same, and neither the changed row of record 77501104 nor the `parent_with_intron` row of the other mate, record 77501185, decides anything. **[inferred]** from the three rows and the rule of the package.

**Why the changed rows are no longer `parent_with_intron`.** The two read bases of every changed row are 10 bases out from the junction (`probe_before` and `probe_after` against `read_base_before` and `read_base_after`). At a reach of 10 the rule after the change asks for 8 bases of the intron aligned between the two read bases (`intron_bases_needed`: the 10 that the read can show, less a fifth of them). The changed rows have 1, 5, or 7. The 37th row, record 77501104, has 5 aligned and 1 skipped, so it is not shown to hold the intron, and it is not shown to lack it either: it is `unclear`. **[inferred]** from the columns of the changed rows and the function. I called `intron_bases_needed` of the checkout after with the lengths of the three introns (58, 73, 292), a reach of 10, and the slack of the summary of step E (10): it gives 8, 8, 8. **[ran]**

*Corrected after the review of pull request 53.* The first version of this report said here that a molecule with a changed row counts only when no other row of it at that intron is `parent_with_intron`, and that the third intron keeps its counts because of the `parent_with_intron` row of the other mate. That was wrong, as the rule above and the example show. No number of the run changed. **[read]** (the review)

**What the specification expects, and what the run found:**

| Expected | Found |  |
|---|---|---|
| Every changed row goes from `parent_with_intron` to `unclear` | 37 of 37 | as expected |
| No column but `category` differs | `category` | as expected |
| No intron loses a call | 0 lost by `meets_min_support`, 0 by `resolved_meets_min_support` | as expected |
| No intron loses a molecule | 0 introns with fewer supporting or resolved molecules after | as expected |
| No more than 9,687 rows change | 37 | as expected |
| Resolved support is the same before and after | the same at every intron with another count | as expected |

`surprise.py`, my script for this decision, printed `surprise: no` (`provenance/run-logs/F.surprise.txt`). **So the control on the same files was left out,** as the specification says: there is no `control_after/` and no `compare/rule_on_the_same_files`. **[ran]**

**The first twenty changed rows** (`compare/rule.changed_rows.tsv`, which is in the folder whole, with all 27 columns; these are 16 of them). They are there to be looked at, and are no sample: **[ran]**

| `category_before` | `record_number` | `read_name` | `mate` | `gene_id` | `transcript_id` | `junction_index` | `intron_start` | `intron_end` | `genome_before` | `genome_after` | `extra` | `records` | `intron_aligned` | `intron_skipped` | `category` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `parent_with_intron` | 2084231 | `SRR10728584.988694` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 2262721 | `SRR10728584.1072499` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 2262739 | `SRR10728584.1072499` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 11002876 | `SRR10728584.5181663` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 13099197 | `SRR10728584.6170199` | 2 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 14023662 | `SRR10728584.6602128` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 23885044 | `SRR10728584.11226795` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 30369201 | `SRR10728584.14273466` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 30369218 | `SRR10728584.14273466` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 32268238 | `SRR10728584.15158669` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 32268271 | `SRR10728584.15158669` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 32298425 | `SRR10728584.15172422` | 2 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 36751971 | `SRR10728584.17259303` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 36752007 | `SRR10728584.17259303` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 38173084 | `SRR10728584.17921308` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 38173102 | `SRR10728584.17921308` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 42084795 | `SRR10728584.19765900` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 42388528 | `SRR10728584.19907844` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 42388569 | `SRR10728584.19907844` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 43630668 | `SRR10728584.20489574` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |

**The genome records of the reads of the first five rows** (`provenance/run-logs/F.genome_records_of_the_first_five.tsv`, from `genome/supporting.sam` by read name). The five rows are of 4 read names, since two of them are the two mates of one read, and the file has the records of both mates of each: **[ran]**

| Read name | Flag | Contig | Position | CIGAR |
|---|---:|---|---:|---|
| `SRR10728584.988694` | 99 | `NC_004354.4` | 14,282,134 | `84M1D66M` |
| `SRR10728584.988694` | 147 | `NC_004354.4` | 14,282,232 | `5S145M` |
| `SRR10728584.1072499` | 83 | `NC_004354.4` | 16,019,257 | `150M` |
| `SRR10728584.1072499` | 163 | `NC_004354.4` | 16,019,246 | `150M` |
| `SRR10728584.5181663` | 83 | `NC_004354.4` | 14,282,105 | `113M1D37M` |
| `SRR10728584.5181663` | 163 | `NC_004354.4` | 14,281,903 | `150M` |
| `SRR10728584.6170199` | 83 | `NC_004354.4` | 14,282,149 | `69M1D81M` |
| `SRR10728584.6170199` | 163 | `NC_004354.4` | 14,282,107 | `111M1D39M` |

**An addition of mine: what the genome record of every changed row does at its intron** (`provenance/run-logs/F.intron_bases_of_the_changed_rows.tsv`, from `provenance/scripts/intron_bases_of_changed_rows.py`, which I ran from the login node after the job). For each changed row it takes the genome record that the row names (`record_before` and `record_after`, which are one record in every changed row), checks that the record is of the read group, read, and mate of the row, and counts from the CIGAR the bases of the intron to which a read base is aligned, and the aligned bases of the record before and after the intron. That is 37 records. **In each of them, read bases are aligned to between 19 and 107 bases of the intron,** while `intron_aligned` of the row, which counts between the two read bases at the probe alone, is 1, 5, or 7. 9 of the records also have aligned bases after the last base of the intron. All 37: **[ran]**

| Read name | Mate | Gene | Length of the intron | `intron_aligned` of the row | Flag | Position | CIGAR | Bases of the intron with an aligned read base | Aligned bases before the intron | After it |
|---|---:|---|---:|---:|---:|---:|---|---:|---:|---:|
| `SRR10728584.988694` | 1 | `Dmel_CG32602` | 58 | 7 | 99 | 14,282,134 | `84M1D66M` | 57 | 57 | 36 |
| `SRR10728584.1072499` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,257 | `150M` | 59 | 91 | 0 |
| `SRR10728584.1072499` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,246 | `150M` | 48 | 102 | 0 |
| `SRR10728584.5181663` | 1 | `Dmel_CG32602` | 58 | 7 | 83 | 14,282,105 | `113M1D37M` | 57 | 86 | 7 |
| `SRR10728584.6170199` | 2 | `Dmel_CG32602` | 58 | 7 | 163 | 14,282,107 | `111M1D39M` | 57 | 84 | 9 |
| `SRR10728584.6602128` | 1 | `Dmel_CG32602` | 58 | 7 | 83 | 14,282,120 | `98M1D52M` | 57 | 71 | 22 |
| `SRR10728584.11226795` | 1 | `Dmel_CG32602` | 58 | 7 | 83 | 14,282,121 | `97M1D53M` | 57 | 70 | 23 |
| `SRR10728584.14273466` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,288 | `150M` | 90 | 60 | 0 |
| `SRR10728584.14273466` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,246 | `150M` | 48 | 102 | 0 |
| `SRR10728584.15158669` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,271 | `17S133M` | 56 | 77 | 0 |
| `SRR10728584.15158669` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,271 | `133M17S` | 56 | 77 | 0 |
| `SRR10728584.15172422` | 2 | `Dmel_CG32602` | 58 | 7 | 163 | 14,282,139 | `79M1D71M` | 57 | 52 | 41 |
| `SRR10728584.17259303` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,288 | `150M` | 90 | 60 | 0 |
| `SRR10728584.17259303` | 2 | `Dmel_CG32580` | 292 | 1 | 147 | 16,019,304 | `150M` | 106 | 44 | 0 |
| `SRR10728584.17921308` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,301 | `150M` | 103 | 47 | 0 |
| `SRR10728584.17921308` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,296 | `150M` | 98 | 52 | 0 |
| `SRR10728584.19765900` | 1 | `Dmel_CG32602` | 58 | 7 | 99 | 14,282,127 | `91M1D59M` | 57 | 64 | 29 |
| `SRR10728584.19907844` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,259 | `150M` | 61 | 89 | 0 |
| `SRR10728584.19907844` | 2 | `Dmel_CG32580` | 292 | 1 | 147 | 16,019,261 | `150M` | 63 | 87 | 0 |
| `SRR10728584.20489574` | 1 | `Dmel_CG32602` | 58 | 7 | 99 | 14,282,079 | `139M1D11M` | 38 | 112 | 0 |
| `SRR10728584.22746208` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,232 | `150M` | 34 | 116 | 0 |
| `SRR10728584.27553249` | 1 | `Dmel_CG32602` | 58 | 7 | 99 | 14,282,111 | `107M1D43M` | 57 | 80 | 13 |
| `SRR10728584.28128059` | 2 | `Dmel_CG32602` | 58 | 7 | 147 | 14,282,092 | `126M1D24M` | 51 | 99 | 0 |
| `SRR10728584.29518610` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,255 | `150M` | 57 | 93 | 0 |
| `SRR10728584.30440608` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,278 | `150M` | 80 | 70 | 0 |
| `SRR10728584.30440608` | 2 | `Dmel_CG32580` | 292 | 1 | 147 | 16,019,305 | `150M` | 107 | 43 | 0 |
| `SRR10728584.31599760` | 2 | `Dmel_CG32602` | 58 | 7 | 163 | 14,282,150 | `68M1D82M` | 57 | 41 | 52 |
| `SRR10728584.32656754` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,229 | `150M` | 31 | 119 | 0 |
| `SRR10728584.34337622` | 2 | `Dmel_CG32602` | 58 | 7 | 147 | 14,282,091 | `127M1D23M` | 50 | 100 | 0 |
| `SRR10728584.36430362` | 1 | `Dmel_CG32602` | 73 | 5 | 99 | 14,283,801 | `134M1D16M` | 19 | 131 | 0 |
| `SRR10728584.38375817` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,249 | `150M` | 51 | 99 | 0 |
| `SRR10728584.38375817` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,250 | `150M` | 52 | 98 | 0 |
| `SRR10728584.39652711` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,316 | `21S129M` | 97 | 32 | 0 |
| `SRR10728584.39652711` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,316 | `130M20S` | 98 | 32 | 0 |
| `SRR10728584.40085842` | 2 | `Dmel_CG32602` | 58 | 7 | 163 | 14,282,076 | `142M1D8M` | 35 | 115 | 0 |
| `SRR10728584.40920860` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,276 | `150M` | 78 | 72 | 0 |
| `SRR10728584.40920860` | 2 | `Dmel_CG32580` | 292 | 1 | 147 | 16,019,284 | `150M` | 86 | 64 | 0 |

This describes records, and it is no measure of accuracy: nobody knows where these reads came from. I did not look at the sequence of a read, and I did not ask why the transcript record and the genome record of a read place the junction differently. **[read]** (the specification, and the script)


## 11. Step G, part S: the molecules between genes, again

The three comparisons of the tables of step E with those of step B (`provenance/run-logs/G.cmp.txt`, without the trace of the shell): **[ran]**

```
genome/iso1/iso1.genome_evidence.tsv control/iso1/iso1.genome_evidence.tsv differ: char 510019, line 2695
genome/iso1/iso1.genome_support.tsv control/iso1/iso1.genome_support.tsv differ: char 86105, line 1221
genome/iso1/iso1.genome_intron_support.tsv control/iso1/iso1.genome_intron_support.tsv differ: char 52154, line 433
```

The job printed `the three tables of step E equal those of step B: no`. **All three differ, so steps G and H ran.** **[ran]**

The line that the command printed (`G.between_genes.txt`): **[ran]**

```
184 introns called in 134 genes. 31 of the introns have a supporting molecule with a row at another gene.
```

`compare/between_genes.summary.json`, whole: **[ran]**

```json
{
  "rows_table": "genome/iso1/iso1.genome_evidence.tsv",
  "introns_table": "genome/iso1/iso1.genome_intron_support.tsv",
  "min_support": 10,
  "evidence_rows": 100269,
  "molecules": 51509,
  "molecules_at_two_or_more_genes": 4562,
  "molecules_counting_for_two_or_more_genes": 4495,
  "introns": 1018,
  "introns_called": 184,
  "genes_called": 134,
  "genes_called_before_the_genome_stage": 187,
  "supporting_molecules_at_another_gene": 4542,
  "introns_called_with_a_molecule_at_another_gene": 31,
  "genes_called_with_a_molecule_at_another_gene": 28,
  "supporting_molecules_compared_within_a_mate": 4253,
  "introns_called_with_a_molecule_compared_within_a_mate": 30,
  "genes_called_with_a_molecule_compared_within_a_mate": 27,
  "introns_called_that_meet_without_elsewhere_better_by_edit": 184,
  "introns_called_that_meet_on_here_best_by_edit": 176,
  "genes_called_that_keep_an_intron_without_elsewhere_better_by_edit": 134,
  "genes_called_that_keep_an_intron_on_here_best_by_edit": 126,
  "introns_called_that_meet_without_elsewhere_better_by_edit_and_clips": 183,
  "introns_called_that_meet_on_here_best_by_edit_and_clips": 175,
  "genes_called_that_keep_an_intron_without_elsewhere_better_by_edit_and_clips": 133,
  "genes_called_that_keep_an_intron_on_here_best_by_edit_and_clips": 125,
  "gene_pairs": 38,
  "gene_pairs_with_both_called": 18,
  "gene_pairs_with_min_support_at_both": 13
}
```

**Beside the summary of run 010** (`docs/dev/run-reports/010/compare/between_genes.summary.json`): every key has the same value, so the summary of run 010 is the one above, key for key. **[ran]**

`compare/between_genes.legacy.tsv`, whole: **[ran]**

| `list` | `genes` | `with_a_row_here` | `called_before_the_genome_stage` | `called_here` | `called_here_and_not_in_the_list` |
|---|---|---|---|---|---|
| all | 99 | 98 | 97 | 97 | 37 |
| no_alternate | 56 | 55 | 55 | 55 | 79 |
| no_non_overlapping | 97 | 97 | 97 | 97 | 37 |

`compare/between_genes.legacy.tsv` of run 010 is the same file, byte for byte. **[ran]**

What step F of run 010 stated, with the number of run 010 beside each: **[ran]**

|  | This run, after the change | Run 010 |  |
|---|---:|---:|---|
| Molecules of the evidence table | 51,509 | 51,509 | the same |
| Molecules with a row at two or more genes | 4,562 | 4,562 | the same |
| Molecules that count for two or more genes | 4,495 | 4,495 | the same |
| **Shared molecules:** supporting molecules with a row at another gene, by either mate | 4,542 | 4,542 | the same |
| Called introns that have one | 31 of 184 | 31 of 184 | the same |
| Called genes that have one | 28 of 134 | 28 of 134 | the same |
| **Competition within a mate:** supporting molecules of which one mate has a row at an intron and at another gene | 4,253 | 4,253 | the same |
| Called introns that have one | 30 of 184 | 30 of 184 | the same |
| Called genes that have one | 27 of 134 | 27 of 134 | the same |
| Introns called | 184 | 184 | the same |
| Called introns that still meet the minimum without the molecules that fit another gene better, by edit | 184 | 184 | the same |
| With the molecules that fit this gene best alone, by edit | 176 | 176 | the same |
| Without the molecules that fit another gene better, by edit and clips | 183 | 183 | the same |
| With the molecules that fit this gene best alone, by edit and clips | 175 | 175 | the same |
| Genes called | 134 | 134 | the same |
| Called genes that keep an intron without the molecules that fit another gene better, by edit | 134 | 134 | the same |
| With the molecules that fit this gene best alone, by edit | 126 | 126 | the same |
| Without the molecules that fit another gene better, by edit and clips | 133 | 133 | the same |
| With the molecules that fit this gene best alone, by edit and clips | 125 | 125 | the same |
| Pairs of genes with a molecule at both | 38 | 38 | the same |
| With both genes called | 18 | 18 | the same |
| With the minimum support at both | 13 | 13 | the same |

The ten pairs of genes with the most molecules at both, as rows of `compare/between_genes.gene_pairs.tsv` (all 38 pairs are in the folder), in the order of `molecules_at_both`, pairs with the same number in the order of the file: **[ran]**

| `gene_a` | `gene_b` | `molecules_at_both` | `supporting_at_both` | `by_different_mates` | `a_better_by_edit` | `alike_by_edit` | `b_better_by_edit` | `mates_disagree_by_edit` | `a_better_by_edit_and_clips` | `alike_by_edit_and_clips` | `b_better_by_edit_and_clips` | `mates_disagree_by_edit_and_clips` | `introns_called_a` | `introns_called_b` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Dmel_CR40596` | `Dmel_CR45851` | 4065 | 4065 | 272 | 2214 | 121 | 1166 | 292 | 2139 | 111 | 1276 | 267 | 1 | 1 |
| `Dmel_CG12047` | `Dmel_CR46473` | 178 | 123 | 11 | 70 | 12 | 71 | 14 | 104 | 5 | 48 | 10 | 2 | 3 |
| `Dmel_CG7756` | `Dmel_CG8937` | 164 | 164 | 3 | 128 | 1 | 21 | 11 | 10 | 2 | 143 | 6 | 1 | 1 |
| `Dmel_CG5178` | `Dmel_CG7478` | 52 | 52 | 1 | 48 | 3 | 0 | 0 | 41 | 3 | 7 | 0 | 1 | 1 |
| `Dmel_CR30508` | `Dmel_CR31143` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR30508` | `Dmel_CR32127` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR30508` | `Dmel_CR32841` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR31143` | `Dmel_CR32127` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR31143` | `Dmel_CR32841` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR32127` | `Dmel_CR32841` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |

`compare/between_genes.gene_pairs.tsv` of run 010 is the same file, byte for byte. **[ran]**

`compare/between_genes.introns.tsv` has 1,018 introns, as that of run 010 has, and 2 of its rows differ from run 010. The rows that differ, with the columns that differ: **[ran]**

| Gene | Intron start | Intron end | Run 010 to this run |
|---|---:|---:|---|
| `Dmel_CG32580` | 16,019,348 | 16,019,639 | `supporting` 1328 to 1340; `only_here` 1328 to 1340 |
| `Dmel_CG32602` | 14,282,191 | 14,282,248 | `supporting` 585 to 595; `only_here` 585 to 595 |

The supporting molecules of the 184 called introns, summed over the introns, by how they fit (a molecule at two introns is counted at both): **[ran]**

| Measure | Supporting | Only here | Here better | Alike | Elsewhere better | Mates disagree |
|---|---:|---:|---:|---:|---:|---:|
| By edit, this run | 53,498 | 44,875 | 3,794 | 407 | 3,789 | 633 |
| By edit, run 010 | 53,476 | 44,853 | 3,794 | 407 | 3,789 | 633 |
| By edit and clips, this run | 53,498 | 44,875 | 3,867 | 375 | 3,814 | 567 |
| By edit and clips, run 010 | 53,476 | 44,853 | 3,867 | 375 | 3,814 | 567 |


This step describes, and it is no rule. A molecule that fits another gene better is not thereby shown to come from it. **[read]** (run specification 010)

## 12. Step H, part S: the read bases at the junction, again

The two commands printed (`provenance/run-logs/H.records.txt` and `H.compare.txt`): **[ran]**

```
100269 rows of evidence/iso1/iso1.junction_evidence.tsv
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
```

`short/records.tsv` has 100,270 lines: the header and 100,269 rows. Its SHA-256 is `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763`, and `left-on-cluster.tsv` of run report 012 gives `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763` for the table of that run: the same. I compared the two digests and did not read the file of run 012. **[ran]**

`short/aligned.conditions.tsv`, whole: **[ran]**

| `condition` | `rows` | `rows_left` | `rows_rejected` | `counting_rows` | `counting_rows_left` | `counting_rows_rejected` | `molecule_introns` | `molecule_introns_left` | `molecule_introns_lost` | `introns_with_a_molecule_lost` | `introns_called` | `introns_called_left` | `introns_called_lost` | `genes_called` | `genes_called_left` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| as_now | 100269 | 100269 | 0 | 90619 | 90619 | 0 | 54447 | 54447 | 0 | 0 | 184 | 184 | 0 | 134 | 134 |
| aligned_1 | 100269 | 98197 | 2072 | 90619 | 88611 | 2008 | 54447 | 52930 | 1517 | 12 | 184 | 183 | 1 | 134 | 134 |
| aligned_5 | 100269 | 96044 | 4225 | 90619 | 86522 | 4097 | 54447 | 51364 | 3083 | 20 | 184 | 177 | 7 | 134 | 132 |
| aligned_10 | 100269 | 88821 | 11448 | 90619 | 80177 | 10442 | 54447 | 47282 | 7165 | 140 | 184 | 168 | 16 | 134 | 129 |
| not_crossed | 100269 | 96564 | 3705 | 90619 | 86946 | 3673 | 54447 | 51924 | 2523 | 14 | 184 | 182 | 2 | 134 | 134 |
| boundary_aligned | 100269 | 94595 | 5674 | 90619 | 85096 | 5523 | 54447 | 50982 | 3465 | 46 | 184 | 178 | 6 | 134 | 133 |
| junction_held | 100269 | 92993 | 7276 | 90619 | 83798 | 6821 | 54447 | 50127 | 4320 | 59 | 184 | 173 | 11 | 134 | 130 |
| aligned_1_and_not_crossed | 100269 | 96282 | 3987 | 90619 | 86728 | 3891 | 54447 | 51752 | 2695 | 14 | 184 | 182 | 2 | 134 | 134 |
| aligned_5_and_not_crossed | 100269 | 94209 | 6060 | 90619 | 84719 | 5900 | 54447 | 50120 | 4327 | 22 | 184 | 176 | 8 | 134 | 132 |
| aligned_5_and_boundary_aligned | 100269 | 93249 | 7020 | 90619 | 83764 | 6855 | 54447 | 49856 | 4591 | 50 | 184 | 173 | 11 | 134 | 131 |
| aligned_5_and_junction_held | 100269 | 91647 | 8622 | 90619 | 82466 | 8153 | 54447 | 49001 | 5446 | 63 | 184 | 168 | 16 | 134 | 128 |

`short/aligned.summary.json`, whole: **[ran]**

```json
{
  "records": "short/records.tsv",
  "rows": "genome/iso1/iso1.genome_evidence.tsv",
  "introns": "genome/iso1/iso1.genome_intron_support.tsv",
  "overhang": 10,
  "aligned": [
    1,
    5,
    10
  ],
  "min_support": 10,
  "junction_support": "genome/iso1/iso1.genome_support.tsv",
  "classes": null,
  "class_columns": null,
  "row_classes": null,
  "row_class_columns": null,
  "rows_by_boundary": {
    "both": 94595,
    "one": 1969,
    "neither": 3705
  },
  "rows_crossed_by": {
    "D": 3705,
    "N": 0
  },
  "rows_with_read_bases_inserted_at_the_junction": 1602,
  "rows_with_no_aligned_base_on_a_side": 2072,
  "conditions": [
    {
      "condition": "as_now",
      "rows": 100269,
      "rows_left": 100269,
      "rows_rejected": 0,
      "counting_rows": 90619,
      "counting_rows_left": 90619,
      "counting_rows_rejected": 0,
      "molecule_introns": 54447,
      "molecule_introns_left": 54447,
      "molecule_introns_lost": 0,
      "introns_with_a_molecule_lost": 0,
      "introns_called": 184,
      "introns_called_left": 184,
      "introns_called_lost": 0,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_1",
      "rows": 100269,
      "rows_left": 98197,
      "rows_rejected": 2072,
      "counting_rows": 90619,
      "counting_rows_left": 88611,
      "counting_rows_rejected": 2008,
      "molecule_introns": 54447,
      "molecule_introns_left": 52930,
      "molecule_introns_lost": 1517,
      "introns_with_a_molecule_lost": 12,
      "introns_called": 184,
      "introns_called_left": 183,
      "introns_called_lost": 1,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_5",
      "rows": 100269,
      "rows_left": 96044,
      "rows_rejected": 4225,
      "counting_rows": 90619,
      "counting_rows_left": 86522,
      "counting_rows_rejected": 4097,
      "molecule_introns": 54447,
      "molecule_introns_left": 51364,
      "molecule_introns_lost": 3083,
      "introns_with_a_molecule_lost": 20,
      "introns_called": 184,
      "introns_called_left": 177,
      "introns_called_lost": 7,
      "genes_called": 134,
      "genes_called_left": 132
    },
    {
      "condition": "aligned_10",
      "rows": 100269,
      "rows_left": 88821,
      "rows_rejected": 11448,
      "counting_rows": 90619,
      "counting_rows_left": 80177,
      "counting_rows_rejected": 10442,
      "molecule_introns": 54447,
      "molecule_introns_left": 47282,
      "molecule_introns_lost": 7165,
      "introns_with_a_molecule_lost": 140,
      "introns_called": 184,
      "introns_called_left": 168,
      "introns_called_lost": 16,
      "genes_called": 134,
      "genes_called_left": 129
    },
    {
      "condition": "not_crossed",
      "rows": 100269,
      "rows_left": 96564,
      "rows_rejected": 3705,
      "counting_rows": 90619,
      "counting_rows_left": 86946,
      "counting_rows_rejected": 3673,
      "molecule_introns": 54447,
      "molecule_introns_left": 51924,
      "molecule_introns_lost": 2523,
      "introns_with_a_molecule_lost": 14,
      "introns_called": 184,
      "introns_called_left": 182,
      "introns_called_lost": 2,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "boundary_aligned",
      "rows": 100269,
      "rows_left": 94595,
      "rows_rejected": 5674,
      "counting_rows": 90619,
      "counting_rows_left": 85096,
      "counting_rows_rejected": 5523,
      "molecule_introns": 54447,
      "molecule_introns_left": 50982,
      "molecule_introns_lost": 3465,
      "introns_with_a_molecule_lost": 46,
      "introns_called": 184,
      "introns_called_left": 178,
      "introns_called_lost": 6,
      "genes_called": 134,
      "genes_called_left": 133
    },
    {
      "condition": "junction_held",
      "rows": 100269,
      "rows_left": 92993,
      "rows_rejected": 7276,
      "counting_rows": 90619,
      "counting_rows_left": 83798,
      "counting_rows_rejected": 6821,
      "molecule_introns": 54447,
      "molecule_introns_left": 50127,
      "molecule_introns_lost": 4320,
      "introns_with_a_molecule_lost": 59,
      "introns_called": 184,
      "introns_called_left": 173,
      "introns_called_lost": 11,
      "genes_called": 134,
      "genes_called_left": 130
    },
    {
      "condition": "aligned_1_and_not_crossed",
      "rows": 100269,
      "rows_left": 96282,
      "rows_rejected": 3987,
      "counting_rows": 90619,
      "counting_rows_left": 86728,
      "counting_rows_rejected": 3891,
      "molecule_introns": 54447,
      "molecule_introns_left": 51752,
      "molecule_introns_lost": 2695,
      "introns_with_a_molecule_lost": 14,
      "introns_called": 184,
      "introns_called_left": 182,
      "introns_called_lost": 2,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_5_and_not_crossed",
      "rows": 100269,
      "rows_left": 94209,
      "rows_rejected": 6060,
      "counting_rows": 90619,
      "counting_rows_left": 84719,
      "counting_rows_rejected": 5900,
      "molecule_introns": 54447,
      "molecule_introns_left": 50120,
      "molecule_introns_lost": 4327,
      "introns_with_a_molecule_lost": 22,
      "introns_called": 184,
      "introns_called_left": 176,
      "introns_called_lost": 8,
      "genes_called": 134,
      "genes_called_left": 132
    },
    {
      "condition": "aligned_5_and_boundary_aligned",
      "rows": 100269,
      "rows_left": 93249,
      "rows_rejected": 7020,
      "counting_rows": 90619,
      "counting_rows_left": 83764,
      "counting_rows_rejected": 6855,
      "molecule_introns": 54447,
      "molecule_introns_left": 49856,
      "molecule_introns_lost": 4591,
      "introns_with_a_molecule_lost": 50,
      "introns_called": 184,
      "introns_called_left": 173,
      "introns_called_lost": 11,
      "genes_called": 134,
      "genes_called_left": 131
    },
    {
      "condition": "aligned_5_and_junction_held",
      "rows": 100269,
      "rows_left": 91647,
      "rows_rejected": 8622,
      "counting_rows": 90619,
      "counting_rows_left": 82466,
      "counting_rows_rejected": 8153,
      "molecule_introns": 54447,
      "molecule_introns_left": 49001,
      "molecule_introns_lost": 5446,
      "introns_with_a_molecule_lost": 63,
      "introns_called": 184,
      "introns_called_left": 168,
      "introns_called_lost": 16,
      "genes_called": 134,
      "genes_called_left": 128
    }
  ]
}
```

**As it is now** (`as_now`), with run report 012 beside it: 100,269 rows (run 012: 100,269), 90,619 of a category that counts (90,582), 54,447 pairs of a molecule and an intron that count (54,425), 184 introns called (184), of 134 genes (134). `as_now` calls the introns and the genes of the summary of step E: 184 and 134. **[ran]**

No condition has more rows, molecules, or calls than `as_now`. **[ran]**

**Each condition, with the number of part S of run report 012 in brackets where it differs** (`docs/dev/run-reports/012/short/aligned.conditions.tsv`). A share is of the rows, of the rows that count, or of the pairs of a molecule and an intron of this run: **[ran]**

| Condition | Rows rejected | Of them, rows whose category counts | Molecules lost at an intron (`molecule_introns_lost`) | Introns with such a molecule | Introns that keep their call | Genes that keep their call |
|---|---:|---:|---:|---:|---:|---:|
| `as_now` | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 | 184 of 184 | 134 of 134 |
| `aligned_1` | 2,072 (2.1%) | 2,008 (2.2%) [1,972] | 1,517 (2.8%) [1,495] | 12 | 183 of 184 | 134 of 134 |
| `aligned_5` | 4,225 (4.2%) | 4,097 (4.5%) [4,060] | 3,083 (5.7%) [3,061] | 20 | 177 of 184 | 132 of 134 |
| `aligned_10` | 11,448 (11.4%) | 10,442 (11.5%) [10,405] | 7,165 (13.2%) [7,143] | 140 | 168 of 184 | 129 of 134 |
| `not_crossed` | 3,705 (3.7%) | 3,673 (4.1%) [3,637] | 2,523 (4.6%) [2,502] | 14 | 182 of 184 | 134 of 134 |
| `boundary_aligned` | 5,674 (5.7%) | 5,523 (6.1%) [5,486] | 3,465 (6.4%) [3,443] | 46 | 178 of 184 | 133 of 134 |
| `junction_held` | 7,276 (7.3%) | 6,821 (7.5%) [6,784] | 4,320 (7.9%) [4,298] | 59 | 173 of 184 | 130 of 134 |
| `aligned_1_and_not_crossed` | 3,987 (4.0%) | 3,891 (4.3%) [3,855] | 2,695 (4.9%) [2,674] | 14 | 182 of 184 | 134 of 134 |
| `aligned_5_and_not_crossed` | 6,060 (6.0%) | 5,900 (6.5%) [5,863] | 4,327 (7.9%) [4,305] | 22 | 176 of 184 | 132 of 134 |
| `aligned_5_and_boundary_aligned` | 7,020 (7.0%) | 6,855 (7.6%) [6,818] | 4,591 (8.4%) [4,569] | 50 | 173 of 184 | 131 of 134 |
| `aligned_5_and_junction_held` | 8,622 (8.6%) | 8,153 (9.0%) [8,116] | 5,446 (10.0%) [5,424] | 63 | 168 of 184 | 128 of 134 |

**The introns that keep their call were compared with those of run 012 as sets, and not by their counts alone** (`short/aligned.introns.tsv` of this run, which the specification does not ask for and which is not in the folder, and `docs/dev/run-reports/012/short/aligned.introns.tsv`; an intron by its gene, contig, start, and end): under each of the 11 conditions the introns that keep their call are the same introns as in run 012, and so the genes are the same genes. **[ran]**

Of the 15 columns of numbers, those that differ from run 012 on some line are `counting_rows`, `counting_rows_left`, `counting_rows_rejected`, `molecule_introns`, `molecule_introns_left`, `molecule_introns_lost`. Those that are the same on every line are `rows`, `rows_left`, `rows_rejected`, `introns_with_a_molecule_lost`, `introns_called`, `introns_called_left`, `introns_called_lost`, `genes_called`, `genes_called_left`. **[ran]**

**What the records do at the junction** (`short/aligned.summary.json` and `short/aligned.kinds.tsv`), with run 012 beside it: **[ran]**

| Rows | This run | Share of 100,269 | Run 012 |
|---|---:|---:|---:|
| `boundary` `both` | 94,595 | 94.3% | 94,595 |
| `boundary` `one` | 1,969 | 2.0% | 1,969 |
| `boundary` `neither` | 3,705 | 3.7% | 3,705 |
| `crossed_by` `D` | 3,705 | 3.7% | 3,705 |
| `crossed_by` `N` | 0 | 0.0% | 0 |
| `crossed_by` empty (not crossed) | 96,564 | 96.3% | 96,564 |
| read bases inserted at the junction | 1,602 | 1.6% | 1,602 |
| no aligned base on a side (`smaller_flank` 0) | 2,072 | 2.1% | 2,072 |

The rows by `boundary` and `crossed_by` together (summed from `short/aligned.kinds.tsv`): **[ran]**

| `boundary` | `crossed_by` | Rows | Share |
|---|---|---:|---:|
| `both` | not crossed | 94,595 | 94.3% |
| `neither` | `D` | 3,705 | 3.7% |
| `one` | not crossed | 1,969 | 2.0% |

The ten kinds with the most rows, of 89 kinds: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | Rows | Share |
|---:|---|---|---:|---|---:|---:|
| 10 | `both` | . | 0 | `elsewhere` | 75,557 | 75.4% |
| 10 | `both` | . | 0 | `parent_with_intron` | 8,340 | 8.3% |
| 10 | `both` | . | 0 | `not_aligned` | 2,730 | 2.7% |
| 9 | `both` | . | 0 | `elsewhere` | 2,169 | 2.2% |
| 0 | `neither` | `D` | 0 | `elsewhere` | 1,676 | 1.7% |
| 5 | `neither` | `D` | 0 | `elsewhere` | 1,461 | 1.5% |
| 10 | `both` | . | 1 | `elsewhere` | 993 | 1.0% |
| 8 | `both` | . | 0 | `elsewhere` | 735 | 0.7% |
| 4 | `both` | . | 0 | `elsewhere` | 617 | 0.6% |
| 4 | `one` | . | 0 | `elsewhere` | 592 | 0.6% |

`short/aligned.kinds.tsv` has 89 kinds and that of run 012 89. The kinds whose rows differ between the two, 4 of them: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | Rows, run 012 | Rows, this run |
|---|---|---|---|---|---:|---:|
| 0 | neither | D | 0 | parent_with_intron | 36 | 0 |
| 0 | neither | D | 0 | unclear | 75 | 111 |
| 4 | one | . | 0 | parent_with_intron | 48 | 47 |
| 4 | one | . | 0 | unclear | 0 | 1 |

**The transcript records of the 37 changed rows of step F** (the lines of `short/records.tsv` with their record number, read, mate, transcript, and junction). 36 of them are crossed by a deletion at the junction, and 36 have no aligned base on a side. They are the rows that moved between the kinds above: **[ran]**

| `crossed_by` | Smaller of `aligned_left` and `aligned_right` | `gap_length` | `before_aligned` | `after_aligned` | Rows |
|---|---:|---:|---|---|---:|
| `D` | 0 | 18 | no | no | 23 |
| `D` | 0 | 21 | no | no | 13 |
| not crossed | 4 | 6 | no | yes | 1 |

`short/aligned.kinds.tsv`, whole: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | `rows` |
|---|---|---|---|---|---|
| 0 | neither | D | 0 | elsewhere | 1676 |
| 0 | neither | D | 0 | unclear | 111 |
| 0 | neither | D | 0 | not_aligned | 3 |
| 0 | one | . | 0 | elsewhere | 218 |
| 0 | one | . | 0 | parent_with_intron | 64 |
| 1 | both | . | 0 | elsewhere | 404 |
| 1 | both | . | 0 | not_aligned | 12 |
| 1 | both | . | 0 | parent_without_intron | 10 |
| 1 | neither | D | 0 | elsewhere | 27 |
| 1 | neither | D | 0 | unclear | 1 |
| 1 | one | . | 0 | elsewhere | 44 |
| 2 | both | . | 0 | unclear | 37 |
| 2 | both | . | 0 | elsewhere | 9 |
| 2 | neither | D | 0 | elsewhere | 1 |
| 2 | one | . | 0 | elsewhere | 38 |
| 2 | one | . | 0 | parent_with_intron | 3 |
| 3 | both | . | 0 | elsewhere | 233 |
| 3 | both | . | 0 | parent_with_intron | 8 |
| 3 | both | . | 0 | not_aligned | 6 |
| 3 | neither | D | 0 | elsewhere | 2 |
| 3 | one | . | 0 | not_aligned | 1 |
| 4 | both | . | 0 | elsewhere | 617 |
| 4 | both | . | 0 | parent_with_intron | 6 |
| 4 | both | . | 0 | not_aligned | 4 |
| 4 | neither | D | 0 | elsewhere | 49 |
| 4 | one | . | 0 | elsewhere | 592 |
| 4 | one | . | 0 | parent_with_intron | 47 |
| 4 | one | . | 0 | not_aligned | 1 |
| 4 | one | . | 0 | unclear | 1 |
| 5 | both | . | 0 | elsewhere | 109 |
| 5 | both | . | 0 | not_aligned | 16 |
| 5 | both | . | 0 | parent_with_intron | 6 |
| 5 | neither | D | 0 | elsewhere | 1461 |
| 5 | neither | D | 0 | parent_with_intron | 31 |
| 5 | neither | D | 0 | not_aligned | 29 |
| 5 | one | . | 0 | parent_without_intron | 516 |
| 5 | one | . | 0 | not_aligned | 140 |
| 5 | one | . | 0 | elsewhere | 4 |
| 6 | both | . | 0 | elsewhere | 210 |
| 6 | both | . | 0 | unclear | 79 |
| 6 | both | . | 0 | not_aligned | 19 |
| 6 | both | . | 0 | parent_with_intron | 383 |
| 6 | neither | D | 0 | not_aligned | 1 |
| 6 | neither | D | 0 | parent_with_intron | 1 |
| 6 | one | . | 0 | elsewhere | 80 |
| 6 | one | . | 0 | not_aligned | 6 |
| 7 | both | . | 0 | parent_with_intron | 65 |
| 7 | both | . | 0 | elsewhere | 3 |
| 7 | both | . | 0 | not_aligned | 27 |
| 7 | neither | D | 0 | elsewhere | 206 |
| 7 | neither | D | 0 | not_aligned | 6 |
| 7 | one | . | 0 | parent_without_intron | 5 |
| 7 | one | . | 0 | not_aligned | 8 |
| 8 | both | . | 0 | elsewhere | 735 |
| 8 | both | . | 0 | not_aligned | 97 |
| 8 | both | . | 0 | parent_with_intron | 22 |
| 8 | neither | D | 0 | elsewhere | 100 |
| 8 | one | . | 0 | not_aligned | 55 |
| 8 | one | . | 0 | elsewhere | 3 |
| 8 | one | . | 0 | parent_with_intron | 4 |
| 9 | both | . | 0 | elsewhere | 2169 |
| 9 | both | . | 0 | parent_with_intron | 365 |
| 9 | both | . | 0 | not_aligned | 122 |
| 9 | both | . | 2 | elsewhere | 1 |
| 9 | one | . | 0 | parent_without_intron | 74 |
| 9 | one | . | 0 | not_aligned | 62 |
| 9 | one | . | 0 | parent_with_intron | 1 |
| 9 | one | . | 0 | elsewhere | 2 |
| 10 | both | . | 0 | elsewhere | 75557 |
| 10 | both | . | 0 | parent_with_intron | 8340 |
| 10 | both | . | 0 | parent_without_intron | 495 |
| 10 | both | . | 0 | not_aligned | 2730 |
| 10 | both | . | 0 | unclear | 98 |
| 10 | both | . | 1 | elsewhere | 993 |
| 10 | both | . | 1 | not_aligned | 53 |
| 10 | both | . | 1 | unclear | 63 |
| 10 | both | . | 1 | parent_without_intron | 45 |
| 10 | both | . | 1 | parent_with_intron | 105 |
| 10 | both | . | 2 | parent_with_intron | 157 |
| 10 | both | . | 3 | elsewhere | 79 |
| 10 | both | . | 3 | parent_without_intron | 1 |
| 10 | both | . | 3 | not_aligned | 2 |
| 10 | both | . | 4 | elsewhere | 45 |
| 10 | both | . | 4 | parent_with_intron | 39 |
| 10 | both | . | 4 | not_aligned | 13 |
| 10 | both | . | 5 | parent_with_intron | 3 |
| 10 | both | . | 6 | elsewhere | 1 |
| 10 | both | . | 6 | parent_without_intron | 1 |
| 10 | both | . | 6 | not_aligned | 1 |


A condition is a description and no rule, and a junction that loses its call under a condition is not thereby shown to be wrong. **[read]** (run specification 012)

## 13. Step I, part L: the long reads, before and after

The lines that the two commands printed (`provenance/run-logs/I.genome_evidence.before.txt` and `I.genome_evidence.after.txt`), before and then after: **[ran]**

```
Looked up 673272 evidence rows of 60986 molecules in 69643 genome alignment records. 77621 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 767, of 1501 before. 739 of them meet it with the molecules that are shown to lack the intron there.
Warning: 1 of 60986 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
Looked up 673272 evidence rows of 60986 molecules in 69643 genome alignment records. 77621 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 767, of 1501 before. 739 of them meet it with the molecules that are shown to lack the intron there.
Warning: 1 of 60986 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
```

**The rows before the change equal those of run 009:** the job printed `the rows before the change equal those of run 009` (`I.cmp.txt`). The two `must_be` lines passed: the summary before names `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8` and the summary after `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e`. **[ran]**

The three checks of both summaries say `not_verified`, `not_verified`, and `not_verified_no_header`, which the specification accepts for this part. **[ran]**

The line that the script printed (`provenance/run-logs/I.before_and_after.txt`): **[ran]**

```
673272 rows, 0 with another category. Introns called: 351 before and 351 after, 0 gained and 0 lost.
```

`long/rule.summary.json`, whole: **[ran]**

```json
{
  "rows": 673272,
  "rows_whose_category_changed": 0,
  "rows_by_change": {},
  "columns_only_before": [],
  "columns_only_after": [],
  "columns_that_differ": {},
  "introns": 1413,
  "introns_with_another_count_or_call": 0,
  "call": {
    "introns_called_before": 351,
    "introns_called_after": 351,
    "introns_gained": 0,
    "introns_lost": 0,
    "genes_called_before": 219,
    "genes_called_after": 219,
    "genes_gained": [],
    "genes_lost": []
  },
  "resolved_call": {
    "introns_called_before": 330,
    "introns_called_after": 330,
    "introns_gained": 0,
    "introns_lost": 0,
    "genes_called_before": 204,
    "genes_called_after": 204,
    "genes_gained": [],
    "genes_lost": []
  }
}
```

`long/rule.categories.tsv`, whole: **[ran]**

| `category_before` | `category_after` | `rows` |
|---|---|---|
| elsewhere | elsewhere | 511789 |
| not_aligned | not_aligned | 26589 |
| parent_with_intron | parent_with_intron | 86593 |
| parent_without_intron | parent_without_intron | 4335 |
| unclear | unclear | 43966 |

`long/rule.columns.tsv`, whole: **[ran]**

| `column` | `rows_that_differ` |
|---|---|
| record_number | 0 |
| read_group | 0 |
| read_name | 0 |
| mate | 0 |
| gene_id | 0 |
| transcript_id | 0 |
| junction_index | 0 |
| junction_position | 0 |
| read_base_before | 0 |
| read_base_after | 0 |
| contig | 0 |
| intron_start | 0 |
| intron_end | 0 |
| probe_before | 0 |
| probe_after | 0 |
| genome_before | 0 |
| genome_after | 0 |
| extra | 0 |
| records | 0 |
| record_before | 0 |
| record_after | 0 |
| taken_together | 0 |
| intron_aligned | 0 |
| intron_skipped | 0 |
| explanations | 0 |
| category | 0 |

`long/rule.introns.tsv`, whole. It has its header and no row. The header: **[ran]**

```
gene_id	contig	intron_start	intron_end	supporting_molecules_before	supporting_molecules_after	resolved_molecules_before	resolved_molecules_after	unclear_before	unclear_after	parent_with_intron_before	parent_with_intron_after	call	resolved_call
```

**The rows whose category changed:** 0 of 673,272. No column differs in any row. The two tables have the same columns. **[ran]**

**The introns and the genes that are called, before and after** (from the summary of the comparison): **[ran]**

| By | Introns before | Introns after | Gained | Lost | Genes before | Genes after | Gained | Lost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `meets_min_support` | 351 | 351 | 0 | 0 | 219 | 219 | 0 | 0 |
| `resolved_meets_min_support` | 330 | 330 | 0 | 0 | 204 | 204 | 0 | 0 |

**The genes gained and lost, by name:** none, by either column. **[ran]**

**The introns and the genes that are called were compared as sets, and not by their counts alone.** I read the two tables of introns that the stage wrote, before and after, and took an intron by its gene, contig, start, and end: by `meets_min_support`, the 351 introns before and the 351 after are the same introns, and the 219 genes before and the 219 after are the same genes. The table of run report 009 calls the same introns and genes; by `resolved_meets_min_support`, the 330 introns before and the 330 after are the same introns, and the 204 genes before and the 204 after are the same genes. The table of run report 009 calls the same introns and genes. **[ran]**

**The introns with another count and the same call:** 0 of the 1,413 introns. 0 introns have another count or call in all. **[ran]**

**No row changed,** so there is no `records`, `intron_aligned`, or `intron_skipped` of a changed row to count. `long/rule.changed_rows.tsv` has its header and no row. **[ran]**

The two summaries of the stage differ in `code_revision` and in nothing else. The three tables of the stage are the same before and after: the summaries give one SHA-256 for each (`rows_table_sha256`, `support_table_sha256`, `intron_support_table_sha256`). **[ran]**

The junctions, introns, and genes that meet the minimum support, from the two summaries, beside those of run 009 (`docs/dev/run-reports/009/genome/cli.w10/cli.w10.genome_evidence.summary.json`): **[ran]**

|  | Before the change | After the change | Run 009 |  |
|---|---:|---:|---:|---|
| Junctions with support before the stage | 3,196 | 3,196 | 3,196 | the same |
| Junctions that meet the minimum before | 1,501 | 1,501 | 1,501 | the same |
| Junctions that meet it after | 767 | 767 | 767 | the same |
| Junctions that meet it on resolved molecules alone | 739 | 739 | 739 | the same |
| Introns that meet the minimum before | 627 | 627 | 627 | the same |
| Introns that meet it after | 351 | 351 | 351 | the same |
| Introns that meet it on resolved molecules alone | 330 | 330 | 330 | the same |
| Genes that meet the minimum before, by a junction | 462 | 462 | 462 | the same |
| Genes that meet it after, by a junction | 219 | 219 | 219 | the same |
| Genes that meet it after, by an intron | 219 | 219 | 219 | the same |

The specification names 767 junctions kept of 1,501 at this window and probe: both runs of this step give 767 of 1,501. **[ran]**

The rows by category: **[ran]**

| Category | Before the change | After the change | Run 009 |
|---|---:|---:|---:|
| `elsewhere` | 511,789 | 511,789 | 511,789 |
| `parent_without_intron` | 4,335 | 4,335 | 4,335 |
| `unclear` | 43,966 | 43,966 | 43,966 |
| `not_aligned` | 26,589 | 26,589 | 26,589 |
| `parent_with_intron` | 86,593 | 86,593 | 86,593 |

`surprise.py` printed `surprise: no` for this part (`I.surprise.txt`). **[ran]**


The specification expects that at a probe of 50 the two rules can differ in one case only, a record that leaves more than ten read bases between the two read bases unaligned. No row of this sample is such a case, since no row changed. **[inferred]**

## 14. What the specification expected, and what was found

- **[ran]** **Step B:** the three comparisons were expected to pass, with 85,668, 1,147, 353, 3,414, and 9,687 rows. They passed, with those rows (section 7).
- **[ran]** **Step C:** both tables were expected to be those of run 010 byte for byte, with 100,269 and 2,402 rows of data. They are (section 8).
- **[ran]** **Step D:** the records were expected to be those of run 010, 107,090 of them. They are (section 9).
- **[ran]** **Step E:** the three checks, one sample, and the commit after at both stages. All as asked (section 9).
- **[ran]** **Step F:** every changed row from `parent_with_intron` to `unclear`, no column but `category`, no intron that loses a call or a molecule, resolved support the same. All as expected. The specification offered no number for the rows that change: 37 do (section 10).
- **[ran]** **Step I:** every changed row explained by one record, from `parent_with_intron` to `unclear`. No row changed (section 13).

## 15. Wall time and peak memory

Wall time and maximum resident set size of every command that ran under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | the code before, read from its checkout (job of part S) | 0.82 | 21,120 | 0.02 | 0 | `provenance/time/A.before.41720591.time` |
| A | the code after (job of part S) | 0.13 | 21,504 | 0.02 | 0 | `provenance/time/A.after.41720591.time` |
| A | the code before (job of part L) | 1.01 | 20,736 | 0.02 | 0 | `provenance/time/A.before.41720592.time` |
| A | the code after (job of part L) | 0.18 | 21,888 | 0.02 | 0 | `provenance/time/A.after.41720592.time` |
| B | `genome-evidence` with the code before, probe 10 | 8.00 | 735,368 | 0.70 | 0 | `provenance/time/B.genome_evidence.time` |
| C | `samtools view -h` of `bam/transcripts.bam` | 525.09 | 10,836 | 0.01 | 0 | `provenance/time/C.samtools_view.time` |
| C | `junction-evidence` with the code after | 525.17 | 92,956 | 0.09 | 0 | `provenance/time/C.junction_evidence.time` |
| D | `samtools view -h -N` of `bam/genome.bam` | 44.49 | 7,680 | 0.01 | 0 | `provenance/time/D.samtools_view.time` |
| E | `genome-evidence` with the code after, probe 10 | 8.92 | 735,916 | 0.70 | 0 | `provenance/time/E.genome_evidence.time` |
| E | the check of the summary | 0.04 | 10,368 | 0.01 | 0 | `provenance/time/E.check.time` |
| F | `before_and_after.py` | 1.38 | 16,128 | 0.02 | 0 | `provenance/time/F.before_and_after.time` |
| G | `between_genes.py compare` | 2.68 | 326,388 | 0.31 | 0 | `provenance/time/G.between_genes.time` |
| H | `samtools view` of `bam/transcripts.bam` | 192.02 | 10,368 | 0.01 | 0 | `provenance/time/H.samtools_view.time` |
| H | `aligned_at_junction.py records` | 192.09 | 243,784 | 0.23 | 0 | `provenance/time/H.records.time` |
| H | `aligned_at_junction.py compare` | 2.40 | 342,332 | 0.33 | 0 | `provenance/time/H.compare.time` |
| I | `genome-evidence` with the code before, probe 50 | 51.66 | 3,231,876 | 3.08 | 0 | `provenance/time/I.genome_evidence.before.time` |
| I | `genome-evidence` with the code after, probe 50 | 45.70 | 3,231,572 | 3.08 | 0 | `provenance/time/I.genome_evidence.after.time` |
| I | `before_and_after.py` | 8.83 | 17,664 | 0.02 | 0 | `provenance/time/I.before_and_after.time` |

The seconds of each step as the job scripts counted them, which hold everything that a step did (`provenance/run-logs/main.seconds.JOB.txt`): **[ran]**

| Job |  | Step | Seconds |
|---|---|---|---:|
| 41720590 | the checks | `checks_L` | 10 |
| 41720590 | the checks | `checks_S` | 34 |
| 41720591 | part S | `A` | 2 |
| 41720591 | part S | `B` | 9 |
| 41720591 | part S | `C` | 525 |
| 41720591 | part S | `D` | 45 |
| 41720591 | part S | `E` | 9 |
| 41720591 | part S | `F` | 2 |
| 41720591 | part S | `G` | 3 |
| 41720591 | part S | `H` | 195 |
| 41720591 | part S | `left_S` | 0 |
| 41720592 | part L | `need_L` | 0 |
| 41720592 | part L | `A` | 4 |
| 41720592 | part L | `I` | 107 |
| 41720592 | part L | `left_L` | 1 |


## 16. Known limits

- **[read]** No truth. A row that goes from `parent_with_intron` to `unclear` counts as support afterwards because nothing is shown of it. It is not thereby a read of a copy. (the specification)
- **[read]** Part S is one sample of the strain of the reference with pairs of 150 bases, and part L one sample of long reads. Most runs of the lines of Tan et al. have mates of 45 to 75 bases. (the specification)
- **[read]** The two parts use two junction tables and two probes, and are not compared with each other. (the specification)
- **[read]** Steps G and H describe. Neither is a rule. (the specification)
- **[read]** The control of step B shows that the code before the change gives the rows of run 010. It does not show that those rows were right. (the specification)
- **[inferred]** My addition of section 10 counts aligned bases from a CIGAR. An aligned base is not a matching base, and the count says nothing of how well a read fits the intron.

What I propose, and did not do: **[proposed]**

- **[proposed]** **A look by the design agent at the 37 changed rows of part S.** By their genome records the reads are aligned over 19 to 107 bases of the intron, and 36 of the 37 transcript records are crossed by a deletion at the junction. After the change these rows are `unclear` and count as support. Whether that is what the rule should do with them is a question for the design and no finding of this run. The calls do not depend on them here: the two introns had 1,328 and 585 supporting molecules before.

## 17. Files

In `docs/dev/run-reports/013/`: **[ran]**

| Path | What it is |
|---|---|
| `013-report.md` | This report |
| `control/iso1/iso1.genome_evidence.summary.json` | Step B: the summary of the control |
| `evidence/iso1/iso1.junction_evidence.summary.json` | Step C: the summary of the evidence, made again |
| `genome/iso1/iso1.genome_evidence.summary.json`, `iso1.genome_support.tsv`, `iso1.genome_intron_support.tsv` | Step E: the summary and the two support tables of the rule after the change |
| `compare/rule.summary.json`, `.categories.tsv`, `.columns.tsv`, `.introns.tsv`, `.changed_rows.tsv` | Step F: before and after, part S |
| `compare/between_genes.summary.json`, `.introns.tsv`, `.gene_pairs.tsv`, `.legacy.tsv` | Step G |
| `short/aligned.conditions.tsv`, `.kinds.tsv`, `.summary.json` | Step H |
| `long/before/before.genome_evidence.summary.json`, `long/after/after.genome_evidence.summary.json` | Step I: the summaries of the two runs |
| `long/rule.summary.json`, `.categories.tsv`, `.columns.tsv`, `.introns.tsv`, `.changed_rows.tsv` | Step I: before and after, part L |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of the files that stay on the cluster |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts, `surprise.py`, `intron_bases_of_changed_rows.py`, and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package lists of the two environments |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

The control on the same files of step F did not run, so the folder has no `compare/rule_on_the_same_files`. No FASTQ, BAM, or SAM file is in the folder, and no evidence table or row table but the 37 changed rows. **[ran]**

The files that stay on the cluster, 8 files, 396,320,164 bytes (`left-on-cluster.tsv`). They are the two tables of step C, `genome/supporting.sam`, the row tables of steps B, E, and I, and `short/records.tsv`. Every table of points 4 and 5 of the deliverables is in the folder: **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/evidence/iso1/iso1.junction_evidence.tsv` | 15,726,350 | 100,270 | `7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4` |
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/evidence/iso1/iso1.junction_support.tsv` | 129,883 | 2,403 | `08d502f17869a859ef442b6bd13ecbf10c8470c8860d1a470a50a02b60573bf6` |
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/supporting.sam` | 48,779,596 | 108,964 | `851e1e7786a9281bab65a719c61440d95b835aeb660ec8a544ea6d448f1e6316` |
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/control/iso1/iso1.genome_evidence.tsv` | 19,569,032 | 100,270 | `4418876260605c17432bca850d2f798b01eb5f408728b05338883e0ebabba843` |
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv` | 19,568,625 | 100,270 | `0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/long/before/before.genome_evidence.tsv` | 142,109,840 | 673,273 | `1411a6b6f5599948fa864ed52dc792cad58ce14cc1149275836a0f43e3a4abb0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/long/after/after.genome_evidence.tsv` | 142,109,840 | 673,273 | `1411a6b6f5599948fa864ed52dc792cad58ce14cc1149275836a0f43e3a4abb0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/short/records.tsv` | 8,326,998 | 100,270 | `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763` |


Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
