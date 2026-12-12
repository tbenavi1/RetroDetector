# Run report 015: one stretch without a gap at the junction

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 12 December 2026
Specification: `docs/dev/run-specs/015-one-stretch-without-a-gap-at-the-junction.md`

**All of it ran: part L (steps A and B) and part S (steps C, D, and E).** The inputs were verified first, and no step stopped. `same_as_run_012.py` ran four times and stopped in none. **[ran]**

**This run measures no accuracy, changes no call, and chooses nothing.** It aligned nothing. Nobody knows where these reads came from. A junction that loses its call under a rule is not thereby shown to be wrong, and one that keeps it is not shown to be right. The condition for Tan et al. is not chosen from this run alone. **[read]** (the specification)

**No gene was looked up, and no read of Tan et al. was touched** (section 3). **[ran]**

**The two samples are two technologies and are not compared with each other.** Part L is the long reads of run 001, and part S the pairs of ISO1. No molecule of one is paired with a molecule of the other. **[read]** (the specification)

Commit: `6812005661447ece1b4d973fa024ca54192fd90a` on `dev`, the merge of pull request 56, in a new clone. It contains the specification, `docs/dev/run-specs/015/same_as_run_012.py`, `docs/dev/run-specs/015/introns_of_part_s.tsv`, and `docs/dev/benchmarks/aligned_at_junction.py` as merged, and run reports 013 and 014. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

How a pair counts, as the specification gives it: one row is one alignment record of one mate at one junction of one transcript, and a condition holds for a molecule at an intron when one row of it passes the whole condition and the genome stage does not leave that row out. **[read]** (the specification)

## 1. Anything surprising, and the results in short

**Nothing stopped, and every statement that the specification says is known beforehand holds,** in steps B, D, and E. `same_as_run_012.py` ran four times and printed 34 lines: 33 begin with `holds` and 1 with `not compared` (the report of run 013 has no intron table, as the specification says). It printed nothing on standard error. **The prediction for steps D and E, which the specification gives as inferred and not known, holds too.** **[ran]**

**What the specification could not say beforehand is what `gapless_K` above 1 costs on real reads** ("For `gapless_K` above 1 I have no number to offer"). Each sample within itself. **[read]** (the specification)

- **On the long reads,** `gapless_5` leaves 207 of 351 called introns, 125 of 219 genes, and 37,792 of 62,217 pairs of a molecule and an intron. `aligned_5_and_junction_held`, the condition of run 012 to set beside it, leaves 299 introns, 194 genes, and 50,633 pairs. 94 genes lose their last call under `gapless_5`, and 25 under `aligned_5_and_junction_held`. From `gapless_1` to `gapless_3` the pairs go from 52,783 to 43,279 and the called introns from 307 to 229, which is the largest step in pairs between two K that follow each other. Of the 12,841 pairs that `gapless_5` leaves fewer than `aligned_5_and_junction_held`, the intron with the most has 823 (6.4%): `CG32708` at `NC_004354.4` 9,086,319 to 9,086,396. **[ran]**
- **On the pairs of ISO1, rows of run 013 (step E),** `gapless_5` leaves 162 of 184 called introns, 124 of 134 genes, and 40,557 of 54,447 pairs of a molecule and an intron. `aligned_5_and_junction_held`, the condition of run 012 to set beside it, leaves 168 introns, 128 genes, and 49,001 pairs. 10 genes lose their last call under `gapless_5`, and 6 under `aligned_5_and_junction_held`. From `gapless_1` to `gapless_3` the pairs go from 50,127 to 41,449 and the called introns from 173 to 168, which is the largest step in pairs between two K that follow each other. Of the 8,444 pairs that `gapless_5` leaves fewer than `aligned_5_and_junction_held`, **7,340 (86.9%) are at one intron,** `Dmel_CR45851` at `NW_007931121.1` 36,404 to 37,482. **[ran]**

**Lines 648 and 693, the two of the stratum `flank` that the review asked this for** (long reads, classes for a K of 5): at line 648 (`CG32506`), 189 of the 190 molecules that count are `inadequate_flank` and none is `gapless`; `gapless_1` leaves 189 and `gapless_3` leaves 0; 376 of the 378 rows that count of that class have, on the left of the junction on the transcript, a deletion of 3 after a run of 2 aligned bases; at line 693 (`CG32744`), 168 of the 173 molecules that count are `inadequate_flank` and none is `gapless`; `gapless_1` leaves 168 and `gapless_3` leaves 0; 311 of the 330 rows that count of that class have, on the right of the junction on the transcript, a deletion of 5 after a run of 1 aligned base. The run does not say where such a gap comes from. **[ran]**


**Part L, the long reads** (`long/aligned.conditions.tsv` and `.genes.tsv`): **[ran]**

| Rule | Molecules at an intron left | Lost | Introns called | Genes called | Genes that lose their last call |
|---|---:|---:|---:|---:|---:|
| `as_now` | 62,217 | 0 (0.0%) | 351 | 219 | 0 |
| `aligned_5_and_boundary_aligned` | 52,144 | 10,073 (16.2%) | 308 | 200 | 19 |
| `aligned_5_and_junction_held` | 50,633 | 11,584 (18.6%) | 299 | 194 | 25 |
| `gapless_1` | 52,783 | 9,434 (15.2%) | 307 | 200 | 19 |
| `gapless_3` | 43,279 | 18,938 (30.4%) | 229 | 138 | 81 |
| `gapless_4` | 39,855 | 22,362 (35.9%) | 214 | 129 | 90 |
| `gapless_5` | 37,792 | 24,425 (39.3%) | 207 | 125 | 94 |
| `gapless_6` | 36,603 | 25,614 (41.2%) | 200 | 124 | 95 |
| `gapless_8` | 34,476 | 27,741 (44.6%) | 185 | 116 | 103 |
| `gapless_10` | 32,811 | 29,406 (47.3%) | 177 | 112 | 107 |

**Step E, the pairs of ISO1 on the rows of run 013, which is the main result for the pairs** (`short/aligned.run013.conditions.tsv` and `.genes.tsv`): **[ran]**

| Rule | Molecules at an intron left | Lost | Introns called | Genes called | Genes that lose their last call |
|---|---:|---:|---:|---:|---:|
| `as_now` | 54,447 | 0 (0.0%) | 184 | 134 | 0 |
| `aligned_5_and_boundary_aligned` | 49,856 | 4,591 (8.4%) | 173 | 131 | 3 |
| `aligned_5_and_junction_held` | 49,001 | 5,446 (10.0%) | 168 | 128 | 6 |
| `gapless_1` | 50,127 | 4,320 (7.9%) | 173 | 130 | 4 |
| `gapless_3` | 41,449 | 12,998 (23.9%) | 168 | 127 | 7 |
| `gapless_4` | 41,137 | 13,310 (24.4%) | 164 | 125 | 9 |
| `gapless_5` | 40,557 | 13,890 (25.5%) | 162 | 124 | 10 |
| `gapless_6` | 40,460 | 13,987 (25.7%) | 160 | 124 | 10 |
| `gapless_8` | 38,565 | 15,882 (29.2%) | 160 | 124 | 10 |
| `gapless_10` | 38,417 | 16,030 (29.4%) | 158 | 122 | 12 |


## 2. Code, tools, and environment

- Commit `6812005661447ece1b4d973fa024ca54192fd90a` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run015/RetroDetector`, checked out at that commit, which was the head of `dev`. `git log` of the clone has the merges of pull requests 54 (`50d79b4`), 55 (`5b2fbf9`), and 56 (`6812005`). **[ran]**
- The checkout was clean when the jobs ran and after each: `git status --porcelain` printed nothing in the setup job and after each of the five jobs, and no ignored file was in it either (`provenance/environment/versions.txt`, and the `*.checkout-status.*` and `*.checkout-ignored.*` files of `provenance/run-logs/`, which are empty). Before the jobs I had written a folder of bytecode into it myself and removed it (section 6, point 9). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16, and samtools 1.16.1 in an environment of its own, as in runs 012 and 014. The package `retrodetector` is not installed: the scripts read it from the checkout. **[ran]**
- `samtools --version` says `samtools 1.16.1` and `Using htslib 1.21`, as in run 012, whose environment was made by the same command. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job. The commands of the specification ran as `python`, without `-I`, so the second setting held and nothing was written into the checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit of C: 6812005661447ece1b4d973fa024ca54192fd90a
status of C: []
ignored files of C: []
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


## 3. No gene was looked up, and no read of Tan et al. was touched

- **[ran]** **No gene was looked up.** I searched for no gene anywhere: not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web. Nothing was compared with the panel of Bai et al., and I did not open `docs/dev/truth-sets/bai-panel-curation/`. A gene in this report is the name that a table of this run gives it. The genes that lose their last call are given as counts, and their names are in `aligned.genes.tsv` of each step, where the script of the checkout wrote them.
- **[ran]** **No read of Tan et al. was touched.** No job and no command of mine in this run read a file of run 008 or anything under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The paths that the jobs read are those of section 5 and the checkout, and the job scripts name no other.
- **[ran]** **Nothing was aligned.** The run called `samtools view` on two alignment files that exist, and the two scripts of the checkout.
- **[ran]** **No setting was chosen from a table of this run.** The conditions and the K are those of the specification, and every command ran once.
- **[ran]** **No read name is in this report or its folder.** The two records tables stay on scratch. The script that put the folder together checks that no table has a column of read names and that no read name of the two records tables is anywhere in the folder (section 6, point 8).

## 4. Commands, Slurm scripts, and jobs

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). Two cores were asked for, since a pipe has two processes, and no command has an option for threads: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41734643 | `rd015_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 2 | 8G | 2026-12-12T11:16:47 | 00:02:16 | COMPLETED, 0:0 | 2617524K | `g-c-1-4-30` |
| 41734644 | `rd015_checks` | `provenance/scripts/checks.sbatch`: the inputs are verified | 2 | 8G | 2026-12-12T11:19:47 | 00:00:18 | COMPLETED, 0:0 | 7284740K | `g-c-1-4-02` |
| 41734645 | `rd015_part_L` | `provenance/scripts/part_L.sbatch`: steps A and B | 2 | 16G | 2026-12-12T11:20:47 | 00:01:12 | COMPLETED, 0:0 | 1925416K | `g-c-1-4-02` |
| 41734646 | `rd015_step_C` | `provenance/scripts/step_C.sbatch`: step C | 2 | 16G | 2026-12-12T11:20:47 | 00:02:41 | COMPLETED, 0:0 | 6601180K | `g-c-1-7-29` |
| 41734647 | `rd015_step_D` | `provenance/scripts/step_D.sbatch`: step D | 2 | 16G | 2026-12-12T11:23:48 | 00:00:05 | COMPLETED, 0:0 | 405492K | `g-c-1-4-02` |
| 41734648 | `rd015_step_E` | `provenance/scripts/step_E.sbatch`: step E | 2 | 16G | 2026-12-12T11:24:48 | 00:00:05 | COMPLETED, 0:0 | 395552K | `g-c-1-4-02` |


`MaxRSS` of `sacct` is that of the whole batch step, and holds the file cache of the job where a job takes checksums of large files. The memory of a command is the number of `/usr/bin/time` in section 12. **[inferred]**

The job ids (`provenance/jobids.txt`): **[ran]**

```
setup=41734643
checks=41734644 (the inputs are verified)
part_L=41734645 (steps A and B)
step_C=41734646
step_D=41734647
step_E=41734648
```


How the jobs were submitted, from the login node. Part L and step C waited for the job of the checks, step D for step C, and step E for steps C and D: **[ran]**

```sh
S0=$(sbatch --parsable hpc/scripts/setup.sbatch)
K0=$(sbatch --parsable --dependency=afterok:$S0 --kill-on-invalid-dep=yes hpc/scripts/checks.sbatch)
PL=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/part_L.sbatch)
SC=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/step_C.sbatch)
SD=$(sbatch --parsable --dependency=afterok:$SC --kill-on-invalid-dep=yes hpc/scripts/step_D.sbatch)
SE=$(sbatch --parsable --dependency=afterok:$SC:$SD --kill-on-invalid-dep=yes hpc/scripts/step_E.sbatch)
```

Every job script reads `provenance/scripts/common.sh` first, which sets `C`, the names of the inputs, and the `PATH`, and goes to the run directory `/scratch/rranallo-benavidez/retrodetector-work/run015/work`, which was new. Then come the lines with which the specification says every job script starts: **[ran]**

```sh
# Run specification 015: settings and helpers shared by the job scripts. Sourced before the lines that the
# specification asks for, since those lines need C. Written by the HPC agent. Nothing here changes an option of
# samtools or of a script of the checkout.
R=/scratch/rranallo-benavidez/retrodetector-work/run015
C=$R/RetroDetector
R1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector
TX_BAM=$R1/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam
E=/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv
ROWS=/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv
W10=/scratch/rranallo-benavidez/retrodetector-work/run010/work
ROWS13=/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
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

input_is() {  # whether the job of the checks found the named input of part S as its report gives it
    [ "$(cat logs/part_S.$1.txt 2> /dev/null)" = "ok" ]
}

why_not() {  # what the job of the checks wrote for the named input of part S
    cat logs/part_S.$1.txt 2> /dev/null || echo "the job of the checks wrote no result"
}

begin() {  # the tools, and the trace of the shell from here on
    which python samtools; python --version; samtools --version | head -2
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
#SBATCH --job-name=rd015_checks
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015: the inputs are verified before anything else. This job reads the inputs and
# writes logs/. It runs no step. A report that does not hold, or a file of part L that is gone or
# differs, ends the job, and no other job starts. A file of part S that is gone or differs is written
# into logs/part_S.NAME.txt, the job goes on, and the steps that need that file are left out.
source /scratch/rranallo-benavidez/retrodetector-work/run015/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/015
REP9=$C/docs/dev/run-reports/009
REP10=$C/docs/dev/run-reports/010
REP12=$C/docs/dev/run-reports/012
REP13=$C/docs/dev/run-reports/013
DRAW=$C/docs/dev/run-specs/014/draw.tsv
K="1 3 4 5 6 8 10"
RECORDS_L_SUM=70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c
RECORDS_S_SUM=c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763
mkdir -p long short
# ---- end of the lines of the specification
begin checks
REP=$C/docs/dev/run-reports

expect() {  # manifest (path bytes lines sha256), path: the SHA-256 line for sha256sum -c
    awk -F '\t' -v path="$2" '$1 == path {print $4 "  " path}' $1
}
lines_of() {  # manifest (path bytes lines sha256), path: the line count that the manifest gives
    awk -F '\t' -v path="$2" '$1 == path {print $3}' $1
}

# the reports in the checkout, each against its own files.sha256: those of runs 009, 010, 012, 013, and
# 014, as the specification asks, and that of run 006, whose left-on-cluster.tsv this job reads.
# The report of run 001 has no files.sha256: its merged_bams.sha256 is as git gives it in a clean checkout.
: > logs/check.reports.txt
for n in 006 009 010 012 013 014; do
    (cd $REP/$n && sha256sum -c files.sha256) > logs/check.report$n.txt
    listed=$(wc -l < $REP/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    if [ "$listed" -ne "$held" ]; then
        echo "the files of report $n are not those of its files.sha256" >&2
        exit 1
    fi
done
(cd $C && git status --porcelain -- docs/dev/run-reports/001 && git ls-files --error-unmatch docs/dev/run-reports/001/provenance/counts/merged_bams.sha256) | tee logs/check.report001.txt
# the files of the specification and the draw are tracked files of the checkout, and the checkout has no change
{ (cd $C && git rev-parse HEAD && git status --porcelain | wc -l)
  sha256sum $S/same_as_run_012.py $S/introns_of_part_s.tsv $B/aligned_at_junction.py $DRAW
  wc -l $S/introns_of_part_s.tsv $DRAW; } | tee logs/check.checkout.txt
# the two checksums of the specification are those that the reports of runs 012 and 013 give for their records tables
{ expect $REP/012/left-on-cluster.tsv /scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv
  expect $REP/012/left-on-cluster.tsv /scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv
  expect $REP/013/left-on-cluster.tsv /scratch/rranallo-benavidez/retrodetector-work/run013/work/short/records.tsv; } | tee logs/check.records_sums.txt
if [ "$(cut -d ' ' -f 1 logs/check.records_sums.txt | tr '\n' ' ')" != "$RECORDS_L_SUM $RECORDS_S_SUM $RECORDS_S_SUM " ]; then
    echo "the reports of runs 012 and 013 do not give the two checksums of the specification for their records tables" >&2
    exit 1
fi

# part L: three files
{ awk -v path="${TX_BAM#$R1/}" -v full="$TX_BAM" '$2 == path {print $1 "  " full}' $REP/001/provenance/counts/merged_bams.sha256
  expect $REP/006/left-on-cluster.tsv $E
  expect $REP/009/left-on-cluster.tsv $ROWS; } > logs/inputs_L.expected.sha256
cat logs/inputs_L.expected.sha256
if [ "$(wc -l < logs/inputs_L.expected.sha256)" -ne 3 ]; then
    echo "not all three files of part L have a line in a manifest" >&2
    exit 1
fi
sha256sum -c logs/inputs_L.expected.sha256 | tee logs/check.inputs_L.txt
if [ "$(grep -c ': OK$' logs/check.inputs_L.txt)" -ne 3 ] || [ "$(wc -l < logs/check.inputs_L.txt)" -ne 3 ]; then
    echo "not all three files of part L were checked" >&2
    exit 1
fi
# the line counts: of the file, of the manifest, and of the specification
{ printf '%s\t%s\t%s\t%s\n' $E "$(wc -l < $E)" "$(lines_of $REP/006/left-on-cluster.tsv $E)" 673273
  printf '%s\t%s\t%s\t%s\n' $ROWS "$(wc -l < $ROWS)" "$(lines_of $REP/009/left-on-cluster.tsv $ROWS)" 673273; } | tee logs/check.lines_L.tsv
if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_L.tsv | wc -l)" -ne 0 ]; then
    echo "a file of part L does not have the lines of its manifest and of the specification" >&2
    exit 1
fi
ls -l $TX_BAM $E $ROWS > logs/inputs_L.ls.txt

# part S: four files in three groups, by the step that needs them. A failure is written down and does
# not end the job.
#   records: bam/transcripts.bam and the evidence table of run 010 (step C, and so steps D and E)
#   rows010: the rows of the genome stage of run 010 (step D)
#   rows013: the rows of the genome stage of run 013 (step E)
check_S() {  # name, the digest that the specification gives or "", the number of files, then pairs of manifest and path
    local name=$1 given=$2 files=$3 manifest path
    shift 3
    : > logs/inputs_S.$name.expected.sha256
    : > logs/check.lines_S.$name.tsv
    : > logs/inputs_S.$name.ls.txt
    while [ $# -gt 0 ]; do
        manifest=$1 path=$2
        shift 2
        expect $manifest $path >> logs/inputs_S.$name.expected.sha256
        if [ ! -f $path ]; then echo "a file of part S ($name) is gone: $path"; return 1; fi
        if [ "${path%.tsv}" != "$path" ]; then
            printf '%s\t%s\t%s\t%s\n' $path "$(wc -l < $path)" "$(lines_of $manifest $path)" 100270 >> logs/check.lines_S.$name.tsv
        fi
        ls -l $path >> logs/inputs_S.$name.ls.txt
    done
    cat logs/inputs_S.$name.expected.sha256
    if [ "$(wc -l < logs/inputs_S.$name.expected.sha256)" -ne $files ]; then echo "a file of part S ($name) has no line in its manifest"; return 1; fi
    if [ -n "$given" ] && [ "$(cut -d ' ' -f 1 logs/inputs_S.$name.expected.sha256)" != "$given" ]; then
        echo "left-on-cluster.tsv of run report 013 does not give the digest of the specification for ROWS13"; return 1
    fi
    sha256sum -c logs/inputs_S.$name.expected.sha256 > logs/check.inputs_S.$name.txt || true
    cat logs/check.inputs_S.$name.txt
    if [ "$(grep -c ': OK$' logs/check.inputs_S.$name.txt)" -ne $files ] || [ "$(wc -l < logs/check.inputs_S.$name.txt)" -ne $files ]; then echo "a file of part S ($name) differs"; return 1; fi
    cat logs/check.lines_S.$name.tsv
    if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_S.$name.tsv | wc -l)" -ne 0 ]; then echo "a file of part S ($name) does not have the lines of its manifest and of the specification"; return 1; fi
    return 0
}
one_S() {  # the arguments of check_S: its result goes into logs/part_S.NAME.txt, as "ok" or as its last line
    local name=$1 code
    set +e
    ( set +x; set -e; check_S "$@" ) > logs/check.part_S.$name.txt 2>&1
    code=$?
    set -e
    cat logs/check.part_S.$name.txt
    if [ $code -eq 0 ]; then echo ok; else tail -n 1 logs/check.part_S.$name.txt; fi | tee logs/part_S.$name.txt
}
one_S records "" 2 $REP/010/left-on-cluster.tsv $W10/bam/transcripts.bam $REP/010/left-on-cluster.tsv $W10/evidence/iso1/iso1.junction_evidence.tsv
one_S rows010 "" 1 $REP/010/left-on-cluster.tsv $W10/genome/iso1/iso1.genome_evidence.tsv
one_S rows013 0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b 1 $REP/013/left-on-cluster.tsv $ROWS13
finish checks
```


`provenance/scripts/part_L.sbatch`, steps A and B: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd015_part_L
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015, steps A and B: part L, the long reads of run 001. The commands are those of
# the specification. Added by the HPC agent, and nothing else: common.sh, /usr/bin/time -v around
# every samtools and python command, the standard output and standard error of each python command
# kept in logs/ and printed, the checksum of the first fourteen columns written down before the line
# that tests it, and the sizes of the files at the end.
source /scratch/rranallo-benavidez/retrodetector-work/run015/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/015
REP9=$C/docs/dev/run-reports/009
REP10=$C/docs/dev/run-reports/010
REP12=$C/docs/dev/run-reports/012
REP13=$C/docs/dev/run-reports/013
DRAW=$C/docs/dev/run-specs/014/draw.tsv
K="1 3 4 5 6 8 10"
RECORDS_L_SUM=70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c
RECORDS_S_SUM=c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763
mkdir -p long short
# ---- end of the lines of the specification
begin part_L

echo "===== step A starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/A.samtools_view.time samtools view $TX_BAM | /usr/bin/time -v -o logs/A.records.time python $B/aligned_at_junction.py records \
    --evidence $E --out long/records.tsv 2> logs/A.records.txt || code=$?
said $code "" logs/A.records.txt
cut -f1-14 long/records.tsv | sha256sum | cut -c1-64 | tee logs/A.first_fourteen.sha256
test "$(cut -f1-14 long/records.tsv | sha256sum | cut -c1-64)" = $RECORDS_L_SUM
echo "the first fourteen columns of long/records.tsv are the table of run 012" | tee logs/A.first_fourteen.txt
echo "step A: $SECONDS seconds" | tee logs/step_A.seconds.$JOB.txt

echo "===== step B starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/B.compare.time \
python $B/aligned_at_junction.py compare --records long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv \
    --gapless $K --gap-introns $DRAW --out long/aligned > logs/B.compare.out.txt 2> logs/B.compare.txt || code=$?
said $code logs/B.compare.out.txt logs/B.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long/records.tsv long/aligned.*; } | tee logs/sizes_and_lines.L.tsv
set -x
code=0
/usr/bin/time -v -o logs/B.same.time \
python $S/same_as_run_012.py --now long/aligned --before $REP12/long/aligned \
    --gapless $K --listed $DRAW > logs/B.same.out.txt 2> logs/B.same.txt || code=$?
said $code logs/B.same.out.txt logs/B.same.txt
echo "step B: $SECONDS seconds" | tee logs/step_B.seconds.$JOB.txt
finish part_L
```


`provenance/scripts/step_C.sbatch`, step C: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd015_step_C
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015, step C: part S, the records of the pairs of ISO1 at their junctions. The
# command is that of the specification. Added by the HPC agent, and nothing else: common.sh, the line
# that ends the job when the job of the checks did not find bam/transcripts.bam and the evidence
# table of run 010 as their report gives them, /usr/bin/time -v around samtools and python, the
# standard error of python kept in logs/ and printed, the checksum of the first fourteen columns
# written down before the line that tests it, and the sizes of the files at the end.
source /scratch/rranallo-benavidez/retrodetector-work/run015/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/015
REP9=$C/docs/dev/run-reports/009
REP10=$C/docs/dev/run-reports/010
REP12=$C/docs/dev/run-reports/012
REP13=$C/docs/dev/run-reports/013
DRAW=$C/docs/dev/run-specs/014/draw.tsv
K="1 3 4 5 6 8 10"
RECORDS_L_SUM=70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c
RECORDS_S_SUM=c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763
mkdir -p long short
# ---- end of the lines of the specification
begin step_C
if ! input_is records; then
    echo "steps C, D, and E are left out: $(why_not records)" | tee logs/C.left_out.txt >&2
    exit 1
fi

echo "===== step C starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/C.samtools_view.time samtools view $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/C.records.time python $B/aligned_at_junction.py records \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv --out short/records.tsv 2> logs/C.records.txt || code=$?
said $code "" logs/C.records.txt
cut -f1-14 short/records.tsv | sha256sum | cut -c1-64 | tee logs/C.first_fourteen.sha256
test "$(cut -f1-14 short/records.tsv | sha256sum | cut -c1-64)" = $RECORDS_S_SUM
echo "the first fourteen columns of short/records.tsv are the table of runs 012 and 013" | tee logs/C.first_fourteen.txt
echo "step C: $SECONDS seconds" | tee logs/step_C.seconds.$JOB.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/records.tsv; } | tee logs/sizes_and_lines.C.tsv
finish step_C
```


`provenance/scripts/step_D.sbatch`, step D: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd015_step_D
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015, step D: part S on the rows of run 010, which run 012 counted. It starts
# after step C has ended without an error. The commands are those of the specification. Added by the
# HPC agent, and nothing else: common.sh, /usr/bin/time -v around every python command, the standard
# output and standard error of each kept in logs/ and printed, and the sizes of the files at the end.
# If the job of the checks did not find the rows of run 010 as their report gives them, this step is
# left out by the rule under Inputs: the job says so in logs/D.left_out.txt and ends without an
# error, so that step E starts, which then leaves out its third command.
source /scratch/rranallo-benavidez/retrodetector-work/run015/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/015
REP9=$C/docs/dev/run-reports/009
REP10=$C/docs/dev/run-reports/010
REP12=$C/docs/dev/run-reports/012
REP13=$C/docs/dev/run-reports/013
DRAW=$C/docs/dev/run-specs/014/draw.tsv
K="1 3 4 5 6 8 10"
RECORDS_L_SUM=70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c
RECORDS_S_SUM=c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763
mkdir -p long short
# ---- end of the lines of the specification
begin step_D
test -s logs/C.first_fourteen.txt
if ! input_is rows010; then
    echo "step D is left out: $(why_not rows010)" | tee logs/D.left_out.txt
    finish step_D
    exit 0
fi

echo "===== step D starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/D.compare.time \
python $B/aligned_at_junction.py compare --records short/records.tsv \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $REP10/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $REP10/genome/iso1/iso1.genome_support.tsv \
    --gapless $K --gap-introns $S/introns_of_part_s.tsv --out short/aligned > logs/D.compare.out.txt 2> logs/D.compare.txt || code=$?
said $code logs/D.compare.out.txt logs/D.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes $(ls short/aligned.* | grep -v '^short/aligned\.run013\.'); } | tee logs/sizes_and_lines.D.tsv
set -x
code=0
/usr/bin/time -v -o logs/D.same.time \
python $S/same_as_run_012.py --now short/aligned --before $REP12/short/aligned \
    --gapless $K --listed $S/introns_of_part_s.tsv > logs/D.same.out.txt 2> logs/D.same.txt || code=$?
said $code logs/D.same.out.txt logs/D.same.txt
echo "step D: $SECONDS seconds" | tee logs/step_D.seconds.$JOB.txt
finish step_D
```


`provenance/scripts/step_E.sbatch`, step E. Its third command is the last line of the job, with nothing behind it: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd015_step_E
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run015/hpc/slurm/%x-%j.err
# Run specification 015, step E: part S on the rows of run 013, as the genome stage decides today. It
# starts after steps C and D have ended without an error. The commands are those of the
# specification. Added by the HPC agent, and nothing else: common.sh, the line that ends the job when
# the job of the checks did not find the rows of run 013 as their report gives them, /usr/bin/time -v
# around every python command, the standard output and standard error of each kept in logs/ and
# printed, and the sizes of the files, which are taken before the third command.
# The third command is the last of the job and stays a command that fails: nothing is behind it, and
# with "set -e" its status is that of the job. What it prints is kept in logs/ and printed when the
# job ends, by the trap. It is left out only if step D was left out by the rule under Inputs, and the
# job then writes "D/E comparison unavailable" with the reason.
source /scratch/rranallo-benavidez/retrodetector-work/run015/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/015
REP9=$C/docs/dev/run-reports/009
REP10=$C/docs/dev/run-reports/010
REP12=$C/docs/dev/run-reports/012
REP13=$C/docs/dev/run-reports/013
DRAW=$C/docs/dev/run-specs/014/draw.tsv
K="1 3 4 5 6 8 10"
RECORDS_L_SUM=70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c
RECORDS_S_SUM=c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763
mkdir -p long short
# ---- end of the lines of the specification
begin step_E
test -s logs/C.first_fourteen.txt
if ! input_is rows013; then
    echo "step E is left out: $(why_not rows013)" | tee logs/E.left_out.txt >&2
    exit 1
fi

echo "===== step E starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/E.compare.time \
python $B/aligned_at_junction.py compare --records short/records.tsv --rows $ROWS13 \
    --introns $REP13/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $REP13/genome/iso1/iso1.genome_support.tsv \
    --gapless $K --gap-introns $S/introns_of_part_s.tsv --out short/aligned.run013 > logs/E.compare.out.txt 2> logs/E.compare.txt || code=$?
said $code logs/E.compare.out.txt logs/E.compare.txt
set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/aligned.run013.*; } | tee logs/sizes_and_lines.E.tsv
set -x
code=0
/usr/bin/time -v -o logs/E.same.time \
python $S/same_as_run_012.py --now short/aligned.run013 --before $REP13/short/aligned \
    --gapless $K --listed $S/introns_of_part_s.tsv > logs/E.same.out.txt 2> logs/E.same.txt || code=$?
said $code logs/E.same.out.txt logs/E.same.txt
echo "step E, the first two commands: $SECONDS seconds" | tee logs/step_E.seconds.$JOB.txt
finish step_E

if [ -s logs/D.left_out.txt ]; then
    echo "D/E comparison unavailable: $(cat logs/D.left_out.txt)" | tee logs/E.gapless_as.unavailable.txt
    exit 0
fi
trap 'cat logs/E.gapless_as.out.txt; cat logs/E.gapless_as.txt >&2' EXIT
set -x
/usr/bin/time -v -o logs/E.gapless_as.time \
python $S/same_as_run_012.py --now short/aligned.run013 --gapless-as short/aligned --gapless $K > logs/E.gapless_as.out.txt 2> logs/E.gapless_as.txt
```


## 5. The inputs, verified first

All checks ran in a job of their own, before anything else. Part L and step C started only after it had ended without an error. A report that did not hold, or a file of part L that was gone or differed, would have ended that job, and nothing else would have run. A file of part S that was gone or differed would have been written down, the step that needs it would have been left out, and the rest would have run. **[ran]**

Each report against its own `files.sha256` (`provenance/run-logs/check.reports.txt`, and one file for each report beside it): **[ran]**

```
report 006: 128 files listed, 128 hold
report 009: 121 files listed, 121 hold
report 010: 113 files listed, 113 hold
report 012: 80 files listed, 80 hold
report 013: 146 files listed, 146 hold
report 014: 141 files listed, 141 hold
```

The report of run 001 has no `files.sha256`. Its `merged_bams.sha256` is a tracked file of the clean checkout, without a change (`provenance/run-logs/check.report001.txt`; an empty status, then the path): **[ran]**

```
docs/dev/run-reports/001/provenance/counts/merged_bams.sha256
```

The checkout: its commit, the number of changed files, and the checksums and line counts of the two scripts, the list of introns of part S, and the draw (`provenance/run-logs/check.checkout.txt`): **[ran]**

```
6812005661447ece1b4d973fa024ca54192fd90a
0
f0dc4af35f0c00e60e27628051d7c4b0ae10a2038411dd0e31bca75ca0772fab  $C/docs/dev/run-specs/015/same_as_run_012.py
b05208a7d684aaaa27c110b43c967bec50e0086b6c7f34aa93092e2c078cd785  $C/docs/dev/run-specs/015/introns_of_part_s.tsv
df9d0c733f5f329860632fb66f1a0bd6ab3cec1118c6a5842f989b847be11076  $C/docs/dev/benchmarks/aligned_at_junction.py
c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384  $C/docs/dev/run-specs/014/draw.tsv
   5 $C/docs/dev/run-specs/015/introns_of_part_s.tsv
  16 $C/docs/dev/run-specs/014/draw.tsv
  21 total
```

The two checksums that the job scripts carry are those that `left-on-cluster.tsv` of run report 012 gives for its two records tables, and that of run report 013 for its own (`provenance/run-logs/check.records_sums.txt`): **[ran]**

```
70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c  /scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv
c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763  /scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv
c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763  /scratch/rranallo-benavidez/retrodetector-work/run013/work/short/records.tsv
```

**Part L,** three files against the manifests that the specification names (`provenance/run-logs/check.inputs_L.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
```

Their lines, of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | 673,273 | 673,273 | 673,273 |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | 673,273 | 673,273 | 673,273 |

**Part S, `bam/transcripts.bam` and the evidence table of run 010, which step C reads:** the result of the check is `ok` (`provenance/run-logs/part_S.records.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/transcripts.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv: OK
```

Lines of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv` | 100,270 | 100,270 | 100,270 |

**Part S, the rows of the genome stage of run 010, which step D reads:** the result of the check is `ok` (`provenance/run-logs/part_S.rows010.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv: OK
```

Lines of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv` | 100,270 | 100,270 | 100,270 |

**Part S, the rows of the genome stage of run 013 (`ROWS13`), which step E reads:** the result of the check is `ok` (`provenance/run-logs/part_S.rows013.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv: OK
```

Lines of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv` | 100,270 | 100,270 | 100,270 |


No input was missing, and none differs. The files of run 001 on scratch are purged on or after Friday 8 January 2027, and those of runs 006 and 009 on or after 15 January, as the specification says. This run ran on 12 December 2026, before both. **[read]** (the specification, and the date of the jobs)

## 6. Deviations from the specification, and additions

1. **[ran]** **Six jobs.** The setup, the checks of the inputs, part L (steps A and B), step C, step D, and step E. Part L and step C ran after the checks, step D after step C, and step E after steps C and D, each with `--dependency=afterok`.
2. **[ran]** **Two cores for each job,** where the specification says that one is enough: steps A and C are a pipe of `samtools view` and `python`, which are two processes. No command has an option for threads.
3. **[ran]** **`/usr/bin/time -v` is around every `samtools` and every `python` command,** each side of a pipe with a record of its own.
4. **[ran]** **The standard output and standard error of each `python` command are kept in files of `logs/` and printed.** The `|| code=$?` after a command is for that: the job prints the files and then ends with the status of the command if it is not 0. None was. **The third command of step E has nothing behind it:** it is the last line of the job, its output goes into two files, and a `trap` prints them when the job ends, whatever its status.
5. **[ran]** **The checksum of the first fourteen columns is computed twice** in steps A and C: once to write it into `logs/`, and then in the line of the specification that tests it.
6. **[ran]** **The checks of the inputs go further than the specification asks.** The report of run 006 was checked against its `files.sha256` too, since its `left-on-cluster.tsv` gives the checksum of `E`. The report of run 001 has no `files.sha256`: its `provenance/counts/merged_bams.sha256`, which gives the checksum of `TX_BAM`, is a tracked file of a clean checkout, and the job of the checks wrote that down. The job also checked that the two checksums of the job scripts are those that run reports 012 and 013 give for their records tables. The files of part S were checked in three groups, by the step that needs them, so that one missing file would leave out its step alone.
7. **[ran]** **"In the report, whole."** The tables that the specification asks for are in this folder whole, as the script wrote them. In this document they are shown as the specification asks to state them. Where a table of one intron from `aligned.intron_gaps.tsv` has more than 30 lines, the 30 with the most rows are shown, and the rest is in the folder. `aligned.gaps.tsv` is shown by side, by what ends the run, by length, and by run, and not line by line.
8. **[ran]** **Checks of the folder, as additions.** The script that puts the folder together refuses a BAM or SAM file and a records table. It refuses any table with a column `read_name`, any read name of the two records tables anywhere in the folder, and any stretch of twenty or more letters of `A`, `C`, `G`, `T`, and `N`. It copies a table of introns or of junctions only if it is under 5,000,000 bytes, which is how I took "under 5 MB".
9. **[ran]** **A folder of bytecode that I wrote into the checkout, and removed.** Before the jobs I ran `python3 docs/dev/benchmarks/aligned_at_junction.py compare --help` on the login node to read its options, without `PYTHONDONTWRITEBYTECODE`. That wrote `src/retrodetector/__pycache__/` with two files, which git ignores. I removed the folder. No tracked file changed, `git status --porcelain --ignored` printed nothing afterwards, and the setup job, which ran after it, recorded a clean checkout without an ignored file.
10. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The checkout, the two environments, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run015/`, as in the runs before. Everything that a step wrote is under `work/`.
11. **[ran]** **What I read outside the directories of rule 5.** To write the job scripts and the scripts of this report I read my own scripts of run 014 (its `hpc/` folder, which is no work directory), and the records of `/usr/bin/time` in run report 012, to ask for enough memory.
12. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.

## 7. Step A, part L: what every record does at its junction

The records step printed, on standard error (`provenance/run-logs/A.records.txt`): **[ran]**

```
673272 rows of /scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv
```

The checksum of the first fourteen columns of `long/records.tsv` (`provenance/run-logs/A.first_fourteen.sha256`): **[ran]**

```
70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c
```

After the test of that checksum the job wrote (`provenance/run-logs/A.first_fourteen.txt`): **[ran]**

```
the first fourteen columns of long/records.tsv are the table of run 012
```


The first fourteen columns of `long/records.tsv` are the table of run 012: the checksum is the one that the specification gives, `70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c`, and step B started. **[ran]**

## 8. Step B, part L: the conditions, the breakdown, and the introns of the draw

### What the commands printed

The comparison printed, on standard error (`provenance/run-logs/B.compare.txt`): **[ran]**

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

**Every line that `same_as_run_012.py` printed,** on standard output (`provenance/run-logs/B.same.out.txt`): **[ran]**

```
holds: the 11 conditions of $C/docs/dev/run-reports/012/long/aligned have the same line in long/aligned
holds: the 1413 introns of $C/docs/dev/run-reports/012/long/aligned have the same 28 columns in long/aligned
holds: the two tables of kinds are the same, byte for byte
holds: the line of gapless_1 is that of junction_held
holds: each of gapless_1, gapless_3, gapless_4, gapless_5, gapless_6, gapless_8, gapless_10 leaves no more than the one before it
holds: gapless_5 leaves no more than aligned_5_and_junction_held
holds: the breakdown has all 673272 rows and the molecules that count now, and its two classes that pass aligned_5_and_junction_held are the rows that it leaves
holds: the table of genes has the introns and the genes of all 18 conditions
holds: at each of the 1413 introns a longer stretch leaves no more molecules
holds: the table of gaps has the rows that count of its two classes, and no run ends at a clip
holds: each of the 15 listed introns has the 9 classes once, on 135 lines, and they add up to its molecules
```

and on standard error (`provenance/run-logs/B.same.txt`, which is empty): **[ran]**


**Known beforehand, part L.** The script of the specification checks these and more, and its lines are above. The numbers that the specification gives, set beside the tables: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| The breakdown has all 673,272 rows | 673,272 rows in `long/aligned.breakdown.tsv`, and 673,272 in the table of conditions | holds |
| `as_now` leaves 351 introns of 219 genes, and 62,217 of 62,217 molecules at an intron | 351 introns of 219 genes, and 62,217 of 62,217 | holds |
| `aligned_5_and_boundary_aligned` leaves 308 introns of 200 genes, and 52,144 of 62,217 molecules at an intron | 308 introns of 200 genes, and 52,144 of 62,217 | holds |
| `aligned_5_and_junction_held` leaves 299 introns of 194 genes, and 50,633 of 62,217 molecules at an intron | 299 introns of 194 genes, and 50,633 of 62,217 | holds |
| `gapless_1` leaves 307 introns of 200 genes, and 52,783 of 62,217 molecules at an intron | 307 introns of 200 genes, and 52,783 of 62,217 | holds |
| The line of `gapless_1` is that of `junction_held` | the same in every column | holds |
| The breakdown by intron has the 15 listed introns and no other, each with the nine classes once, on 135 lines, and the table of gaps by intron has the same introns | 15 introns on 135 lines, and 15 introns in the table of gaps by intron | holds |


### The ten rules

**The ten rules** (`long/aligned.conditions.tsv`, and for the last column `long/aligned.genes.tsv`). The table has 673,272 rows, 586,679 of them with a category that counts, 62,217 pairs of a molecule and an intron that count now, and 351 introns of 219 genes that are called now. "Left" is a count that the rule leaves, and "lost" is the difference from `as_now` of this same step. A gene loses its last call when it has a called intron now and none under the rule: **[ran]**

| Rule | Rows left | Of them, rows whose category counts | Pairs of a molecule and an intron left | Lost | Introns called | Lost | Genes called | Genes that lose their last call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 673,272 | 586,679 | 62,217 | 0 | 351 | 0 | 219 | 0 |
| `aligned_5_and_boundary_aligned` | 243,202 | 170,266 | 52,144 | 10,073 | 308 | 43 | 200 | 19 |
| `aligned_5_and_junction_held` | 220,782 | 153,807 | 50,633 | 11,584 | 299 | 52 | 194 | 25 |
| `gapless_1` | 352,672 | 282,300 | 52,783 | 9,434 | 307 | 44 | 200 | 19 |
| `gapless_3` | 276,722 | 240,564 | 43,279 | 18,938 | 229 | 122 | 138 | 81 |
| `gapless_4` | 205,214 | 175,737 | 39,855 | 22,362 | 214 | 137 | 129 | 90 |
| `gapless_5` | 132,784 | 107,089 | 37,792 | 24,425 | 207 | 144 | 125 | 94 |
| `gapless_6` | 123,401 | 103,610 | 36,603 | 25,614 | 200 | 151 | 124 | 95 |
| `gapless_8` | 99,493 | 81,520 | 34,476 | 27,741 | 185 | 166 | 116 | 103 |
| `gapless_10` | 94,171 | 77,547 | 32,811 | 29,406 | 177 | 174 | 112 | 107 |


For `gapless_K` above 1 the specification offers no number, so there is nothing to set these beside. **[read]** (the specification)

**What `gapless_5` takes beyond `aligned_5_and_junction_held`** (`long/aligned.introns.tsv` and `long/aligned.genes.tsv`): 92 introns that the second keeps called and the first does not, and 69 genes that have a call under the second and none under the first. In pairs of a molecule and an intron, `aligned_5_and_junction_held` leaves 50,633 and `gapless_5` leaves 37,792, which is 12,841 fewer. In rows that count, 153,807 and 107,089. **[ran]**

Where those 12,841 fewer pairs are: 422 introns of the 1,413 of the table have fewer molecules under `gapless_5` than under `aligned_5_and_junction_held`. The five with the largest difference, called or not: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules that count now | Under `aligned_5_and_junction_held` | Under `gapless_5` | Fewer | Of the 12,841 | Called now | Called under `aligned_5_and_junction_held` | Called under `gapless_5` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `CG32708` | `NC_004354.4` | 9,086,319 | 9,086,396 | 824 | 824 | 1 | 823 | 6.4% | yes | yes | no |
| `CG4118` | `NT_037436.4` | 16,577,313 | 16,577,382 | 461 | 458 | 7 | 451 | 3.5% | yes | yes | no |
| `CG32580` | `NC_004354.4` | 16,030,134 | 16,030,304 | 638 | 460 | 93 | 367 | 2.9% | yes | yes | yes |
| `CG32580` | `NC_004354.4` | 16,031,425 | 16,031,489 | 598 | 248 | 20 | 228 | 1.8% | yes | yes | yes |
| `CG1651` | `NC_004353.4` | 115,203 | 115,257 | 492 | 224 | 0 | 224 | 1.7% | yes | yes | no |

Each such intron, with its molecules under both. An intron is called with ten molecules or more: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules that count now | Under `aligned_5_and_junction_held` | Under `gapless_3` | Under `gapless_4` | Under `gapless_5` | The gene keeps another call under `gapless_5` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `CG10327` | `NT_033778.4` | 23,861,461 | 23,862,260 | 156 | 155 | 151 | 150 | 4 | yes |
| `CG10843` | `NT_033778.4` | 9,243,470 | 9,243,521 | 110 | 110 | 0 | 0 | 0 | no |
| `CG11093` | `NC_004353.4` | 969,151 | 969,255 | 10 | 10 | 0 | 0 | 0 | no |
| `CG11407` | `NT_033777.3` | 19,782,023 | 19,782,074 | 189 | 188 | 0 | 0 | 0 | no |
| `CG11951` | `NT_033777.3` | 29,236,180 | 29,236,229 | 99 | 99 | 91 | 0 | 0 | no |
| `CG11958` | `NT_033777.3` | 29,316,170 | 29,316,503 | 267 | 156 | 156 | 156 | 3 | yes |
| `CG11958` | `NT_033777.3` | 29,316,630 | 29,316,719 | 267 | 117 | 3 | 3 | 3 | yes |
| `CG12101` | `NC_004354.4` | 11,111,412 | 11,111,474 | 335 | 139 | 0 | 0 | 0 | no |
| `CG12519` | `NT_037436.4` | 19,472,555 | 19,472,609 | 141 | 141 | 1 | 1 | 0 | no |
| `CG13325` | `NT_033778.4` | 13,124,929 | 13,124,986 | 224 | 224 | 4 | 4 | 4 | no |
| `CG13793` | `NT_033779.5` | 7,717,322 | 7,717,387 | 71 | 71 | 0 | 0 | 0 | no |
| `CG13794` | `NT_033779.5` | 7,720,181 | 7,720,238 | 174 | 174 | 3 | 3 | 0 | no |
| `CG14205` | `NC_004354.4` | 19,594,538 | 19,594,640 | 85 | 84 | 0 | 0 | 0 | no |
| `CG14213` | `NC_004354.4` | 19,639,394 | 19,639,454 | 199 | 197 | 0 | 0 | 0 | yes |
| `CG1455` | `NT_033777.3` | 31,043,471 | 31,043,717 | 236 | 190 | 2 | 2 | 2 | yes |
| `CG1455` | `NT_033777.3` | 31,043,471 | 31,044,054 | 236 | 170 | 0 | 0 | 0 | yes |
| `CG15645` | `NC_004354.4` | 15,577,750 | 15,577,810 | 219 | 101 | 2 | 0 | 0 | yes |
| `CG1651` | `NC_004353.4` | 115,203 | 115,257 | 492 | 224 | 0 | 0 | 0 | no |
| `CG1709` | `NT_033777.3` | 29,132,303 | 29,132,375 | 180 | 180 | 0 | 0 | 0 | yes |
| `CG17174` | `NT_033779.5` | 12,920,294 | 12,920,365 | 181 | 181 | 1 | 1 | 1 | no |
| `CG17176` | `NT_033779.5` | 12,924,689 | 12,924,758 | 164 | 164 | 7 | 1 | 1 | no |
| `CG17632` | `NT_033778.4` | 23,529,627 | 23,537,148 | 100 | 97 | 2 | 2 | 2 | no |
| `CG17759` | `NT_033778.4` | 12,617,585 | 12,617,794 | 87 | 87 | 0 | 0 | 0 | yes |
| `CG18000` | `NC_004354.4` | 20,229,073 | 20,229,139 | 33 | 32 | 2 | 1 | 1 | no |
| `CG18273` | `NC_004354.4` | 483,829 | 483,883 | 172 | 172 | 171 | 0 | 0 | no |
| `CG18749` | `NT_033777.3` | 8,246,401 | 8,246,454 | 57 | 57 | 57 | 1 | 1 | no |
| `CG2221` | `NC_004354.4` | 10,348,855 | 10,356,366 | 68 | 67 | 0 | 0 | 0 | no |
| `CG2999` | `NC_004353.4` | 906,998 | 907,073 | 222 | 222 | 222 | 222 | 1 | no |
| `CG30015` | `NT_033778.4` | 10,843,512 | 10,848,452 | 24 | 23 | 0 | 0 | 0 | no |
| `CG31072` | `NT_033777.3` | 26,855,687 | 26,855,842 | 183 | 183 | 179 | 179 | 0 | yes |
| `CG31646` | `NT_033779.5` | 5,635,785 | 5,636,733 | 176 | 174 | 0 | 0 | 0 | yes |
| `CG31668` | `NT_033779.5` | 2,205,431 | 2,205,486 | 138 | 138 | 138 | 138 | 1 | no |
| `CG31792` | `NT_033779.5` | 19,000,501 | 19,000,564 | 15 | 15 | 15 | 0 | 0 | no |
| `CG32473` | `NT_033777.3` | 13,311,318 | 13,311,403 | 16 | 16 | 16 | 0 | 0 | no |
| `CG32594` | `NC_004354.4` | 15,034,141 | 15,041,615 | 101 | 98 | 1 | 1 | 1 | no |
| `CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 168 | 10 | 8 | 8 | 0 | yes |
| `CG3265` | `NT_033778.4` | 6,753,504 | 6,754,701 | 140 | 135 | 135 | 1 | 0 | yes |
| `CG32708` | `NC_004354.4` | 9,086,319 | 9,086,396 | 824 | 824 | 822 | 11 | 1 | no |
| `CG32767` | `NC_004354.4` | 5,078,027 | 5,078,120 | 135 | 135 | 1 | 0 | 0 | yes |
| `CG32823` | `NC_004354.4` | 20,190,416 | 20,190,482 | 33 | 32 | 2 | 1 | 1 | no |
| `CG33124` | `NT_033779.5` | 2,208,104 | 2,208,161 | 72 | 72 | 71 | 0 | 0 | yes |
| `CG33124` | `NT_033779.5` | 2,208,214 | 2,208,269 | 73 | 73 | 72 | 0 | 0 | yes |
| `CG33497` | `NC_004354.4` | 20,182,692 | 20,182,758 | 33 | 32 | 2 | 1 | 1 | no |
| `CG33556` | `NT_037436.4` | 7,095,401 | 7,111,063 | 71 | 71 | 0 | 0 | 0 | no |
| `CG33722` | `NT_033777.3` | 8,246,401 | 8,246,454 | 57 | 57 | 57 | 1 | 1 | no |
| `CG40196` | `NT_033778.4` | 1,521,507 | 1,527,004 | 28 | 28 | 0 | 0 | 0 | no |
| `CG40196` | `NT_033778.4` | 1,521,560 | 1,526,740 | 31 | 31 | 0 | 0 | 0 | no |
| `CG4021` | `NT_033778.4` | 21,774,168 | 21,774,250 | 107 | 102 | 2 | 2 | 2 | yes |
| `CG40813` | `NC_004354.4` | 22,143,418 | 22,143,490 | 61 | 61 | 0 | 0 | 0 | no |
| `CG4118` | `NT_037436.4` | 16,577,313 | 16,577,382 | 461 | 458 | 8 | 8 | 7 | no |
| `CG41562` | `NC_004354.4` | 22,251,942 | 22,252,014 | 61 | 61 | 0 | 0 | 0 | no |
| `CG42281` | `NT_033779.5` | 12,477,167 | 12,498,524 | 115 | 115 | 0 | 0 | 0 | no |
| `CG45154` | `NC_004354.4` | 21,146,604 | 21,146,699 | 128 | 128 | 0 | 0 | 0 | no |
| `CG4562` | `NT_033777.3` | 19,869,349 | 19,869,409 | 285 | 160 | 0 | 0 | 0 | yes |
| `CG45784` | `NT_033777.3` | 2,461,593 | 2,503,676 | 136 | 136 | 4 | 3 | 3 | no |
| `CG4587` | `NT_033779.5` | 15,679,344 | 15,679,620 | 120 | 120 | 1 | 1 | 1 | no |
| `CG4587` | `NT_033779.5` | 15,714,341 | 15,714,617 | 123 | 123 | 2 | 2 | 2 | no |
| `CG46275` | `NC_004354.4` | 20,198,132 | 20,198,198 | 33 | 32 | 2 | 1 | 1 | no |
| `CG46276` | `NC_004354.4` | 20,205,856 | 20,205,922 | 33 | 32 | 2 | 1 | 1 | no |
| `CG46504` | `NC_004354.4` | 22,148,149 | 22,148,221 | 60 | 60 | 0 | 0 | 0 | no |
| `CG46505` | `NC_004354.4` | 22,153,202 | 22,153,274 | 56 | 56 | 0 | 0 | 0 | no |
| `CG46506` | `NC_004354.4` | 22,158,247 | 22,158,319 | 41 | 41 | 0 | 0 | 0 | no |
| `CG46507` | `NC_004354.4` | 22,163,283 | 22,163,355 | 52 | 52 | 0 | 0 | 0 | no |
| `CG46508` | `NC_004354.4` | 22,168,015 | 22,168,087 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46509` | `NC_004354.4` | 22,173,001 | 22,173,073 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46510` | `NC_004354.4` | 22,177,865 | 22,177,937 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46511` | `NC_004354.4` | 22,182,853 | 22,182,925 | 53 | 53 | 0 | 0 | 0 | no |
| `CG46512` | `NC_004354.4` | 22,187,730 | 22,187,802 | 55 | 55 | 0 | 0 | 0 | no |
| `CG46513` | `NC_004354.4` | 22,192,633 | 22,192,705 | 49 | 49 | 0 | 0 | 0 | no |
| `CG46514` | `NC_004354.4` | 22,197,534 | 22,197,606 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46515` | `NC_004354.4` | 22,202,543 | 22,202,615 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46516` | `NC_004354.4` | 22,212,688 | 22,212,760 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46517` | `NC_004354.4` | 22,217,739 | 22,217,811 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46518` | `NC_004354.4` | 22,226,933 | 22,227,005 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46519` | `NC_004354.4` | 22,231,930 | 22,232,002 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46520` | `NC_004354.4` | 22,236,925 | 22,236,997 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46521` | `NC_004354.4` | 22,241,932 | 22,242,004 | 61 | 61 | 0 | 0 | 0 | no |
| `CG46522` | `NC_004354.4` | 22,246,960 | 22,247,032 | 61 | 61 | 0 | 0 | 0 | no |
| `CG4766` | `NC_004354.4` | 5,998,823 | 5,998,946 | 133 | 133 | 133 | 0 | 0 | yes |
| `CG4900` | `NT_033777.3` | 22,724,052 | 22,724,117 | 202 | 202 | 0 | 0 | 0 | no |
| `CG5001` | `NT_033779.5` | 1,191,910 | 1,191,969 | 150 | 150 | 0 | 0 | 0 | no |
| `CG5887` | `NT_033777.3` | 12,446,315 | 12,446,375 | 11 | 11 | 0 | 0 | 0 | no |
| `CG5925` | `NT_033777.3` | 12,437,071 | 12,437,188 | 183 | 183 | 0 | 0 | 0 | no |
| `CG6342` | `NT_033777.3` | 10,410,557 | 10,410,615 | 176 | 172 | 172 | 0 | 0 | yes |
| `CG6738` | `NT_033777.3` | 23,100,682 | 23,100,734 | 16 | 16 | 0 | 0 | 0 | no |
| `CG7589` | `NT_037436.4` | 17,473,447 | 17,473,691 | 171 | 166 | 0 | 0 | 0 | no |
| `CG8331` | `NT_033778.4` | 14,170,723 | 14,172,289 | 230 | 229 | 8 | 8 | 8 | yes |
| `CG8542` | `NT_033778.4` | 14,254,658 | 14,254,828 | 60 | 60 | 1 | 1 | 1 | no |
| `CG9090` | `NT_033778.4` | 20,279,335 | 20,279,400 | 184 | 184 | 0 | 0 | 0 | no |
| `CG9463` | `NT_033779.5` | 8,766,597 | 8,766,659 | 20 | 10 | 6 | 0 | 0 | no |
| `CG9468` | `NT_033779.5` | 8,778,913 | 8,778,976 | 122 | 93 | 0 | 0 | 0 | no |
| `CG9580` | `NC_004354.4` | 20,174,865 | 20,174,931 | 14 | 14 | 2 | 1 | 1 | no |


### The breakdown

**The breakdown, for a K of 5** (`long/aligned.breakdown.tsv`). A row has one class. A molecule at an intron is `gapless` when one of its rows that count is, `mixed` when its rows that count are of more than one failing class, and `left_out` when none of its rows counts: **[ran]**

| Class | Rows | Rows whose category counts | Pairs of a molecule and an intron |
|---|---:|---:|---:|
| `gapless` | 132,784 | 107,089 | 37,792 |
| `crossed` | 265,371 | 261,240 | 4,404 |
| `one_boundary_base` | 32,703 | 26,574 | 2,956 |
| `no_boundary_base` | 0 | 0 | 0 |
| `inserted_at_boundary` | 22,526 | 16,565 | 1,476 |
| `inadequate_flank` | 131,890 | 128,493 | 811 |
| `gap_beside` | 87,998 | 46,718 | 11,172 |
| `mixed` | 0 | 0 | 3,606 |
| `left_out` | 0 | 0 | 36,367 |
| all | 673,272 | 586,679 | 98,584 |

**Apart: 36,367 pairs of a molecule and an intron are `left_out`.** Such a molecule did not lose support under a rule: it has none now. They are in no count of a rule. **[ran]**

Of the 62,217 pairs that count now, 37,792 are `gapless` (60.7%) and 24,425 are not. Of those 24,425, **the class `gap_beside` holds the most: 11,172 (45.7%)**, which is not more than half of them. The others: `crossed` 4,404 (18.0%), `mixed` 3,606 (14.8%), `one_boundary_base` 2,956 (12.1%), `inserted_at_boundary` 1,476 (6.0%), `inadequate_flank` 811 (3.3%). **[ran]**


### The gaps

**The gaps** (`long/aligned.gaps.tsv`, 185 lines): the rows that count of the classes `inadequate_flank` (128,493 rows) and `gap_beside` (46,718 rows), each row once, by the side with the shorter run. `left` and `right` are on the transcript. A row whose two runs are the same is a `tie`, and is given apart below. No run ends at clipped bases or at the end of an alignment. **[ran]**

By side: **[ran]**

| Class | Rows that count | Shorter run on the `left` | On the `right` | `tie` |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 128,493 | 125,637 | 2,696 | 160 |
| `gap_beside` | 46,718 | 35,334 | 10,646 | 738 |

What ends the shorter run, for the rows that are no tie: **[ran]**

| Class | Rows with one shorter run | Ended by an insertion (`I`) | By a deletion (`D`) | By a skip (`N`) |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 128,333 | 24 (0.0%) | 128,309 (100.0%) | 0 (0.0%) |
| `gap_beside` | 45,980 | 34,435 (74.9%) | 11,545 (25.1%) | 0 (0.0%) |

Its length, in reference bases for a deletion or a skip and in read bases for an insertion. Lengths above 10 are `11+`: **[ran]**

| Class | Ends with | Length 1 | Length 2 | Length 3 | Length 4 | Length 5 | Length 6 | Length 7 | Length 8 | Length 9 | Length 10 | Length 11+ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `I` | 21 | 1 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `inadequate_flank` | `D` | 486 | 1,447 | 837 | 96 | 330 | 1,446 | 2 | 59 | 5 | 310 | 123,291 |
| `gap_beside` | `I` | 24,566 | 1,808 | 3,408 | 3,257 | 862 | 277 | 24 | 212 | 20 | 1 | 0 |
| `gap_beside` | `D` | 7,306 | 1,238 | 2,063 | 87 | 851 | 0 | 0 | 0 | 0 | 0 | 0 |

Its distance from the junction (`run`: the transcript bases next to the junction on that side that the record aligns in one stretch, so a run of 0 means that the gap lies at the base at the junction itself, which a row of these two classes cannot have, and a run of 2 that two bases are aligned before the gap): **[ran]**

| Class | Ends with | Run 1 | Run 2 | Run 3 | Run 4 |
|---|---|---:|---:|---:|---:|
| `inadequate_flank` | `I` | 4 | 20 | 0 | 0 |
| `inadequate_flank` | `D` | 3,677 | 1,294 | 58,083 | 65,255 |
| `gap_beside` | `I` | 6,758 | 21,821 | 4,551 | 1,305 |
| `gap_beside` | `D` | 3,578 | 3,884 | 2,091 | 1,992 |

`short_side`, the side with fewer than five aligned bases in the window, which need not be the side with the shorter run. All rows of the two classes, ties too: **[ran]**

| Class | Short side `left` | `right` | `both` | neither (`.`) |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 127,241 | 1,245 | 7 | 0 |
| `gap_beside` | 0 | 0 | 0 | 46,718 |

**The ties:** 898 rows have two runs of the same length. What ends each, the left one first, over all lengths of the gaps: **[ran]**

| Class | What ends the left run / the right run | Both runs | Rows that count |
|---|---|---:|---:|
| `gap_beside` | `I/I` | 1 | 295 |
| `gap_beside` | `I/I` | 2 | 213 |
| `gap_beside` | `I/I` | 3 | 95 |
| `gap_beside` | `D/I` | 4 | 69 |
| `gap_beside` | `D/I` | 1 | 28 |
| `gap_beside` | `D/D` | 2 | 21 |
| `gap_beside` | `D/D` | 1 | 7 |
| `gap_beside` | `D/D` | 4 | 4 |
| `gap_beside` | `I/I` | 4 | 4 |
| `gap_beside` | `I/D` | 3 | 1 |
| `gap_beside` | `I/D` | 4 | 1 |
| `inadequate_flank` | `I/D` | 1 | 104 |
| `inadequate_flank` | `D/D` | 1 | 24 |
| `inadequate_flank` | `D/D` | 4 | 18 |
| `inadequate_flank` | `D/D` | 2 | 8 |
| `inadequate_flank` | `D/D` | 3 | 3 |
| `inadequate_flank` | `D/I` | 3 | 3 |


The run counts gaps and does not say whether a gap comes from the molecule, from an error of the read, or from where the aligner placed it. **[read]** (the specification)

### The fifteen introns of the draw

**The twelve of the draw, the one joint failure, and the two targeted introns are three groups, and stay apart.** The classes are for a K of 5. **[read]** (the specification)

### The twelve of the draw, on the long reads

Lines 648 and 693, the two of the stratum `flank` that the review asked this for, are first. **[ran]**

The molecules that each rule leaves at the intron (`long/aligned.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 648 | `CG32506` | `flank` | 190 | 190 | 0 | 0 | 189 | 0 | 0 | 0 | 0 | 0 | 0 |
| 693 | `CG32744` | `flank` | 184 | 173 | 0 | 0 | 168 | 0 | 0 | 0 | 0 | 0 | 0 |
| 732 | `CG33236` | `cross` | 15 | 15 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 184 | `CG12819` | `cross` | 155 | 155 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1345 | `CG8799` | `cross` | 58 | 58 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 842 | `CG40196` | `boundary` | 376 | 376 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 848 | `CG4021` | `boundary` | 107 | 107 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 603 | `CG31668` | `boundary` | 148 | 148 | 1 | 1 | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| 159 | `CG12359` | `flank` | 179 | 179 | 0 | 0 | 12 | 0 | 0 | 0 | 0 | 0 | 0 |
| 661 | `CG32580` | `underhalf` | 616 | 616 | 265 | 239 | 351 | 194 | 192 | 18 | 0 | 0 | 0 |
| 335 | `CG1651` | `underhalf` | 492 | 492 | 224 | 224 | 337 | 0 | 0 | 0 | 0 | 0 | 0 |
| 148 | `CG12101` | `underhalf` | 335 | 335 | 139 | 139 | 139 | 0 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`long/aligned.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 648 | `CG32506` | 0 | 0 | 1 | 0 | 0 | 189 | 0 | 0 | 0 | 190 | 190 |
| 693 | `CG32744` | 0 | 4 | 1 | 0 | 0 | 168 | 0 | 0 | 11 | 184 | 173 |
| 732 | `CG33236` | 0 | 8 | 6 | 0 | 0 | 0 | 1 | 0 | 0 | 15 | 15 |
| 184 | `CG12819` | 0 | 155 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 155 | 155 |
| 1345 | `CG8799` | 0 | 58 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 58 | 58 |
| 842 | `CG40196` | 0 | 2 | 369 | 0 | 0 | 0 | 0 | 5 | 0 | 376 | 376 |
| 848 | `CG4021` | 0 | 0 | 107 | 0 | 0 | 0 | 0 | 0 | 0 | 107 | 107 |
| 603 | `CG31668` | 0 | 0 | 147 | 0 | 0 | 0 | 1 | 0 | 0 | 148 | 148 |
| 159 | `CG12359` | 0 | 167 | 0 | 0 | 0 | 12 | 0 | 0 | 0 | 179 | 179 |
| 661 | `CG32580` | 18 | 241 | 0 | 0 | 0 | 0 | 0 | 357 | 0 | 616 | 616 |
| 335 | `CG1651` | 0 | 155 | 0 | 0 | 0 | 113 | 224 | 0 | 0 | 492 | 492 |
| 148 | `CG12101` | 0 | 0 | 196 | 0 | 0 | 0 | 139 | 0 | 0 | 335 | 335 |

#### Line 648: `CG32506`, `draw`, stratum `flank`

`NC_004354.4`, 20,461,597 to 20,461,650. 190 molecules, of which 190 count now and 0 are `left_out`. Of the 190: 0 `gapless`, and of the others 189 `inadequate_flank`, 1 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 3 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 2 | 0 |
| `inadequate_flank` | 378 | 0 |
| all | 380 | 0 |

**Where the nearest gap lies,** for the 378 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 2 | 378 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 3 | 2 | 5+ | `left` | 376 | 188 |
| `inadequate_flank` | `left` | `D` | 6 | 2 | 5+ | `left` | 2 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 693: `CG32744`, `draw`, stratum `flank`

`NC_004354.4`, 6,278,754 to 6,279,135. 184 molecules, of which 173 count now and 11 are `left_out`. Of the 173: 0 `gapless`, and of the others 168 `inadequate_flank`, 4 `crossed`, 1 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 5 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 8 | 0 |
| `one_boundary_base` | 1 | 0 |
| `inadequate_flank` | 330 | 0 |
| `gap_beside` | 0 | 146 |
| all | 339 | 146 |

**Where the nearest gap lies,** for the 330 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `right` | `D` | 1 | 330 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `right` | `D` | 5 | 5+ | 1 | `right` | 311 | 158 |
| `inadequate_flank` | `right` | `D` | 5 | 3 | 1 | `right` | 19 | 10 |

**Apart: the 146 rows of the two classes whose category does not count.** They supply nothing, and their molecules are added to those of no rule: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows whose category does not count |
|---|---|---|---|---:|
| `gap_beside` | `right` | `I` | 1 | 146 |

#### Line 732: `CG33236`, `draw`, stratum `cross`

`NC_004354.4`, 14,061,328 to 14,061,384. 15 molecules, of which 15 count now and 0 are `left_out`. Of the 15: 0 `gapless`, and of the others 8 `crossed`, 6 `one_boundary_base`, 1 `gap_beside`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 3 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 17 | 0 |
| `one_boundary_base` | 12 | 0 |
| `gap_beside` | 1 | 0 |
| all | 30 | 0 |

**Where the nearest gap lies,** for the 1 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `D` | 1 | 1 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `D` | 2 | 1 | 5+ | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 184: `CG12819`, `draw`, stratum `cross`

`NT_033777.3`, 10,337,160 to 10,337,221. 155 molecules, of which 155 count now and 0 are `left_out`. Of the 155: 0 `gapless`, and of the others 155 `crossed`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 316 | 0 |
| all | 316 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 1345: `CG8799`, `draw`, stratum `cross`

`NT_033778.4`, 9,391,421 to 9,391,476. 58 molecules, of which 58 count now and 0 are `left_out`. Of the 58: 0 `gapless`, and of the others 58 `crossed`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 115 | 0 |
| all | 115 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 842: `CG40196`, `draw`, stratum `boundary`

`NT_033778.4`, 1,516,662 to 1,521,331. 376 molecules, of which 376 count now and 0 are `left_out`. Of the 376: 0 `gapless`, and of the others 369 `one_boundary_base`, 5 `mixed`, 2 `crossed`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 5 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 28 | 0 |
| `one_boundary_base` | 2,564 | 0 |
| all | 2,592 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 848: `CG4021`, `draw`, stratum `boundary`

`NT_033778.4`, 21,774,519 to 21,774,589. 107 molecules, of which 107 count now and 0 are `left_out`. Of the 107: 0 `gapless`, and of the others 107 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 107 | 0 |
| all | 107 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 603: `CG31668`, `draw`, stratum `boundary`

`NT_033779.5`, 2,205,868 to 2,205,933. 148 molecules, of which 148 count now and 0 are `left_out`. Of the 148: 0 `gapless`, and of the others 147 `one_boundary_base`, 1 `gap_beside`. Under `gapless_3` 1, under `gapless_4` 1, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 3 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 147 | 0 |
| `gap_beside` | 1 | 0 |
| all | 148 | 0 |

**Where the nearest gap lies,** for the 1 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `I` | 4 | 1 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `I` | 1 | 4 | 5+ | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 159: `CG12359`, `draw`, stratum `flank`

`NC_004354.4`, 19,203,992 to 19,204,063. 179 molecules, of which 179 count now and 0 are `left_out`. Of the 179: 0 `gapless`, and of the others 167 `crossed`, 12 `inadequate_flank`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 4 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 167 | 0 |
| `inadequate_flank` | 12 | 0 |
| all | 179 | 0 |

**Where the nearest gap lies,** for the 12 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 1 | 9 | 75.0% |
| `inadequate_flank` | `left` | `D` | 2 | 3 | 25.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 11+ | 1 | 4 | `left` | 9 | 9 |
| `inadequate_flank` | `left` | `D` | 11+ | 2 | 5+ | `left` | 3 | 3 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 661: `CG32580`, `draw`, stratum `underhalf`

`NC_004354.4`, 16,048,677 to 16,049,412. 616 molecules, of which 616 count now and 0 are `left_out`. Of the 616: 18 `gapless`, and of the others 357 `mixed`, 241 `crossed`. Under `gapless_3` 194, under `gapless_4` 192, and under `gapless_5` 18 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 35 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `gapless` | 21 | 0 |
| `crossed` | 20,742 | 915 |
| `one_boundary_base` | 10 | 0 |
| `inserted_at_boundary` | 231 | 0 |
| `inadequate_flank` | 1,224 | 128 |
| `gap_beside` | 520 | 0 |
| all | 22,748 | 1,043 |

**Where the nearest gap lies,** for the 1,744 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 1 | 1,156 | 66.3% |
| `gap_beside` | `left` | `I` | 4 | 170 | 9.7% |
| `gap_beside` | `left` | `D` | 1 | 168 | 9.6% |
| `gap_beside` | `left` | `D` | 4 | 97 | 5.6% |
| `inadequate_flank` | `left` | `D` | 2 | 68 | 3.9% |
| `gap_beside` | `tie` | `D/I` | 4 | 65 | 3.7% |
| `gap_beside` | `left` | `I` | 3 | 6 | 0.3% |
| `gap_beside` | `left` | `I` | 1 | 4 | 0.2% |
| `gap_beside` | `left` | `I` | 2 | 3 | 0.2% |
| `gap_beside` | `tie` | `I/I` | 2 | 2 | 0.1% |
| `gap_beside` | `tie` | `I/I` | 3 | 2 | 0.1% |
| `gap_beside` | `tie` | `I/I` | 4 | 2 | 0.1% |
| `gap_beside` | `right` | `I` | 4 | 1 | 0.1% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 11+ | 1 | 5+ | `left` | 1,143 | 165 |
| `gap_beside` | `left` | `D` | 1 | 1 | 5+ | `.` | 164 | 98 |
| `gap_beside` | `left` | `D` | 3 | 4 | 5+ | `.` | 97 | 55 |
| `gap_beside` | `left` | `I` | 2 | 4 | 5+ | `.` | 86 | 79 |
| `gap_beside` | `left` | `I` | 4 | 4 | 5+ | `.` | 83 | 64 |
| `inadequate_flank` | `left` | `D` | 11+ | 2 | 5+ | `left` | 68 | 68 |
| `gap_beside` | `tie` | `D/I` | 2/4 | 4 | 4 | `.` | 63 | 40 |
| `inadequate_flank` | `left` | `D` | 1 | 1 | 5+ | `left` | 13 | 13 |
| `gap_beside` | `left` | `D` | 1 | 1 | 2 | `.` | 4 | 3 |
| `gap_beside` | `left` | `I` | 1 | 1 | 5+ | `.` | 3 | 2 |
| `gap_beside` | `left` | `I` | 1 | 3 | 5+ | `.` | 3 | 2 |
| `gap_beside` | `left` | `I` | 2 | 3 | 5+ | `.` | 3 | 2 |
| `gap_beside` | `left` | `I` | 6 | 2 | 5+ | `.` | 3 | 3 |
| `gap_beside` | `tie` | `D/I` | 1/4 | 4 | 4 | `.` | 2 | 1 |
| `gap_beside` | `tie` | `I/I` | 1/8 | 3 | 3 | `.` | 2 | 2 |
| `gap_beside` | `tie` | `I/I` | 2/3 | 2 | 2 | `.` | 2 | 1 |
| `gap_beside` | `left` | `I` | 3 | 1 | 4 | `.` | 1 | 1 |
| `gap_beside` | `left` | `I` | 3 | 4 | 5+ | `.` | 1 | 1 |
| `gap_beside` | `right` | `I` | 2 | 5+ | 4 | `.` | 1 | 1 |
| `gap_beside` | `tie` | `I/I` | 2/1 | 4 | 4 | `.` | 1 | 1 |
| `gap_beside` | `tie` | `I/I` | 3/1 | 4 | 4 | `.` | 1 | 1 |

**Apart: the 128 rows of the two classes whose category does not count.** They supply nothing, and their molecules are added to those of no rule: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows whose category does not count |
|---|---|---|---|---:|
| `inadequate_flank` | `left` | `D` | 1 | 108 |
| `inadequate_flank` | `left` | `D` | 2 | 20 |

#### Line 335: `CG1651`, `draw`, stratum `underhalf`

`NC_004353.4`, 115,203 to 115,257. 492 molecules, of which 492 count now and 0 are `left_out`. Of the 492: 0 `gapless`, and of the others 224 `gap_beside`, 155 `crossed`, 113 `inadequate_flank`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 10 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 155 | 0 |
| `inadequate_flank` | 113 | 0 |
| `gap_beside` | 377 | 0 |
| all | 645 | 0 |

**Where the nearest gap lies,** for the 490 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `I` | 1 | 377 | 76.9% |
| `inadequate_flank` | `left` | `D` | 1 | 113 | 23.1% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `I` | 4 | 1 | 3 | `.` | 328 | 208 |
| `inadequate_flank` | `left` | `D` | 11+ | 1 | 5+ | `left` | 113 | 113 |
| `gap_beside` | `left` | `I` | 3 | 1 | 3 | `.` | 34 | 31 |
| `gap_beside` | `left` | `I` | 1 | 1 | 5+ | `.` | 8 | 8 |
| `gap_beside` | `left` | `I` | 4 | 1 | 4 | `.` | 3 | 3 |
| `gap_beside` | `left` | `I` | 2 | 1 | 3 | `.` | 2 | 2 |
| `gap_beside` | `left` | `I` | 10 | 1 | 5+ | `.` | 1 | 1 |
| `gap_beside` | `left` | `I` | 3 | 1 | 4 | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 148: `CG12101`, `draw`, stratum `underhalf`

`NC_004354.4`, 11,111,412 to 11,111,474. 335 molecules, of which 335 count now and 0 are `left_out`. Of the 335: 0 `gapless`, and of the others 196 `one_boundary_base`, 139 `gap_beside`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 6 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 392 | 0 |
| `gap_beside` | 278 | 0 |
| all | 670 | 0 |

**Where the nearest gap lies,** for the 278 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `right` | `D` | 2 | 276 | 99.3% |
| `gap_beside` | `right` | `D` | 1 | 2 | 0.7% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `right` | `D` | 3 | 3 | 2 | `.` | 276 | 138 |
| `gap_beside` | `right` | `D` | 3 | 3 | 1 | `.` | 2 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

### The one joint failure, on the long reads

The molecules that each rule leaves at the intron (`long/aligned.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 669 | `CG32602` | `joint` | 162 | 162 | 4 | 4 | 157 | 157 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`long/aligned.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 669 | `CG32602` | 0 | 0 | 3 | 0 | 0 | 3 | 0 | 156 | 0 | 162 | 162 |

#### Line 669: `CG32602`, `singleton`, stratum `joint`

`NC_004354.4`, 14,282,191 to 14,282,248. 162 molecules, of which 162 count now and 0 are `left_out`. Of the 162: 0 `gapless`, and of the others 156 `mixed`, 3 `one_boundary_base`, 3 `inadequate_flank`. Under `gapless_3` 157, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 37 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 6,341 | 443 |
| `one_boundary_base` | 1,981 | 138 |
| `inserted_at_boundary` | 12 | 0 |
| `inadequate_flank` | 3,494 | 146 |
| `gap_beside` | 6 | 0 |
| all | 11,834 | 727 |

**Where the nearest gap lies,** for the 3,500 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 3 | 3,479 | 99.4% |
| `inadequate_flank` | `right` | `D` | 2 | 11 | 0.3% |
| `gap_beside` | `left` | `D` | 3 | 6 | 0.2% |
| `inadequate_flank` | `left` | `D` | 2 | 2 | 0.1% |
| `inadequate_flank` | `right` | `I` | 2 | 2 | 0.1% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 11+ | 3 | 5+ | `left` | 3,462 | 157 |
| `inadequate_flank` | `left` | `D` | 1 | 3 | 5+ | `left` | 10 | 5 |
| `inadequate_flank` | `right` | `D` | 1 | 3 | 2 | `left` | 10 | 6 |
| `inadequate_flank` | `left` | `D` | 11+ | 3 | 4 | `left` | 7 | 5 |
| `gap_beside` | `left` | `D` | 3 | 3 | 5+ | `.` | 6 | 4 |
| `inadequate_flank` | `left` | `D` | 11+ | 2 | 5+ | `left` | 2 | 2 |
| `inadequate_flank` | `right` | `I` | 1 | 3 | 2 | `left` | 2 | 2 |
| `inadequate_flank` | `right` | `D` | 11+ | 5+ | 2 | `right` | 1 | 1 |

**Apart: the 146 rows of the two classes whose category does not count.** They supply nothing, and their molecules are added to those of no rule: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows whose category does not count |
|---|---|---|---|---:|
| `inadequate_flank` | `left` | `D` | 3 | 146 |

### The two targeted introns, on the long reads

The molecules that each rule leaves at the intron (`long/aligned.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 480 | `CG2033` | `boundary` | 166 | 166 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 533 | `CG3019` | `boundary` | 142 | 142 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`long/aligned.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 480 | `CG2033` | 0 | 1 | 164 | 0 | 0 | 0 | 1 | 0 | 0 | 166 | 166 |
| 533 | `CG3019` | 0 | 0 | 142 | 0 | 0 | 0 | 0 | 0 | 0 | 142 | 142 |

#### Line 480: `CG2033`, `targeted`, stratum `boundary`

`NC_004354.4`, 13,337,540 to 13,337,602. 166 molecules, of which 166 count now and 0 are `left_out`. Of the 166: 0 `gapless`, and of the others 164 `one_boundary_base`, 1 `crossed`, 1 `gap_beside`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 4 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 1 | 0 |
| `one_boundary_base` | 164 | 0 |
| `gap_beside` | 1 | 0 |
| all | 166 | 0 |

**Where the nearest gap lies,** for the 1 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `D` | 2 | 1 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `D` | 3 | 2 | 5+ | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 533: `CG3019`, `targeted`, stratum `boundary`

`NC_004354.4`, 1,033,408 to 1,040,986. 142 molecules, of which 142 count now and 0 are `left_out`. Of the 142: 0 `gapless`, and of the others 142 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 284 | 0 |
| all | 284 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**


### The sites of run report 014

**The sites of run report 014** (`docs/dev/run-reports/014/long/inspect.sites.tsv`), each with the molecules that every one of the ten rules leaves there (`long/aligned.introns.tsv`). A site is `drawn`, `candidate`, or `context` as run 014 named it, and the offsets are its start and its end less those of the drawn intron. The molecules of every site here are as many as run 014 counted there. "(not called)" marks a count under ten, or a site that is not informative. The column of molecules has every molecule with a row at the site, whether it counts or not. **No form is named as the copied one.** The table: **[ran]**

| Line | Gene | Relation in run 014 | Site start | Site end | Start offset | End offset | Molecules | Called now | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | -1160 | -98 | 166 | yes | 166 | 166 | 166 | 166 | 163 | 159 | 159 | 159 | 155 | 155 |
| 480 | `CG2033` | `drawn` | 13,337,540 | 13,337,602 | 0 | 0 | 166 | yes | 166 | 1 (not called) | 1 (not called) | 1 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | 0 | 4 | 166 | yes | 166 | 166 | 166 | 166 | 165 | 164 | 163 | 163 | 161 | 157 |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,610 | 0 | 8 | 166 | yes | 166 | 166 | 1 (not called) | 1 (not called) | 1 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | -6 | -5 | 77 | yes | 77 | 77 | 77 | 77 | 77 | 77 | 77 | 77 | 76 | 76 |
| 533 | `CG3019` | `drawn` | 1,033,408 | 1,040,986 | 0 | 0 | 142 | yes | 142 | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) |


Run 014 found the same molecules at the forms of `CG2033`. The table adds how many each form keeps under each rule, and nothing on which form a molecule came from. **[read]** (the specification, and run report 014)

## 9. Step C, part S: what every record does at its junction

The records step printed, on standard error (`provenance/run-logs/C.records.txt`): **[ran]**

```
100269 rows of /scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv
```

The checksum of the first fourteen columns of `short/records.tsv` (`provenance/run-logs/C.first_fourteen.sha256`): **[ran]**

```
c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763
```

After the test of that checksum the job wrote (`provenance/run-logs/C.first_fourteen.txt`): **[ran]**

```
the first fourteen columns of short/records.tsv are the table of runs 012 and 013
```


The first fourteen columns of `short/records.tsv` are the table of runs 012 and 013: the checksum is the one that the specification gives, `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763`, and steps D and E started. **[ran]**

## 10. Step D, part S on the rows of run 010, which run 012 counted

**This step reproduces run 012.** Its ten rules are in one table here, and the rest of what step B asks for is given from step E. **[read]** (the specification)

The comparison printed, on standard error (`provenance/run-logs/D.compare.txt`): **[ran]**

```
as_now: 0 of 100269 rows rejected, 0 of 54425 molecules at an intron lost, 184 of 184 introns still called
aligned_1: 2072 of 100269 rows rejected, 1495 of 54425 molecules at an intron lost, 183 of 184 introns still called
aligned_5: 4225 of 100269 rows rejected, 3061 of 54425 molecules at an intron lost, 177 of 184 introns still called
aligned_10: 11448 of 100269 rows rejected, 7143 of 54425 molecules at an intron lost, 168 of 184 introns still called
not_crossed: 3705 of 100269 rows rejected, 2502 of 54425 molecules at an intron lost, 182 of 184 introns still called
boundary_aligned: 5674 of 100269 rows rejected, 3443 of 54425 molecules at an intron lost, 178 of 184 introns still called
junction_held: 7276 of 100269 rows rejected, 4298 of 54425 molecules at an intron lost, 173 of 184 introns still called
aligned_1_and_not_crossed: 3987 of 100269 rows rejected, 2674 of 54425 molecules at an intron lost, 182 of 184 introns still called
aligned_5_and_not_crossed: 6060 of 100269 rows rejected, 4305 of 54425 molecules at an intron lost, 176 of 184 introns still called
aligned_5_and_boundary_aligned: 7020 of 100269 rows rejected, 4569 of 54425 molecules at an intron lost, 173 of 184 introns still called
aligned_5_and_junction_held: 8622 of 100269 rows rejected, 5424 of 54425 molecules at an intron lost, 168 of 184 introns still called
gapless_1: 7276 of 100269 rows rejected, 4298 of 54425 molecules at an intron lost, 173 of 184 introns still called
gapless_3: 19764 of 100269 rows rejected, 12976 of 54425 molecules at an intron lost, 168 of 184 introns still called
gapless_4: 20181 of 100269 rows rejected, 13288 of 54425 molecules at an intron lost, 164 of 184 introns still called
gapless_5: 20894 of 100269 rows rejected, 13868 of 54425 molecules at an intron lost, 162 of 184 introns still called
gapless_6: 21399 of 100269 rows rejected, 13965 of 54425 molecules at an intron lost, 160 of 184 introns still called
gapless_8: 24061 of 100269 rows rejected, 15860 of 54425 molecules at an intron lost, 160 of 184 introns still called
gapless_10: 24286 of 100269 rows rejected, 16008 of 54425 molecules at an intron lost, 158 of 184 introns still called
```

**Every line that `same_as_run_012.py` printed,** on standard output (`provenance/run-logs/D.same.out.txt`): **[ran]**

```
holds: the 11 conditions of $C/docs/dev/run-reports/012/short/aligned have the same line in short/aligned
holds: the 1018 introns of $C/docs/dev/run-reports/012/short/aligned have the same 28 columns in short/aligned
holds: the two tables of kinds are the same, byte for byte
holds: the line of gapless_1 is that of junction_held
holds: each of gapless_1, gapless_3, gapless_4, gapless_5, gapless_6, gapless_8, gapless_10 leaves no more than the one before it
holds: gapless_5 leaves no more than aligned_5_and_junction_held
holds: the breakdown has all 100269 rows and the molecules that count now, and its two classes that pass aligned_5_and_junction_held are the rows that it leaves
holds: the table of genes has the introns and the genes of all 18 conditions
holds: at each of the 1018 introns a longer stretch leaves no more molecules
holds: the table of gaps has the rows that count of its two classes, and no run ends at a clip
holds: each of the 4 listed introns has the 9 classes once, on 36 lines, and they add up to its molecules
```

and on standard error (`provenance/run-logs/D.same.txt`, which is empty): **[ran]**


**Known beforehand, step D.** The numbers that the specification gives, set beside the tables: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| The breakdown has all 100,269 rows | 100,269 rows in `short/aligned.breakdown.tsv`, and 100,269 in the table of conditions | holds |
| `as_now` leaves 184 introns of 134 genes, and 54,425 of 54,425 molecules at an intron | 184 introns of 134 genes, and 54,425 of 54,425 | holds |
| `aligned_5_and_boundary_aligned` leaves 173 introns of 131 genes, and 49,856 of 54,425 molecules at an intron | 173 introns of 131 genes, and 49,856 of 54,425 | holds |
| `aligned_5_and_junction_held` leaves 168 introns of 128 genes, and 49,001 of 54,425 molecules at an intron | 168 introns of 128 genes, and 49,001 of 54,425 | holds |
| `gapless_1` leaves 173 introns of 130 genes, and 50,127 of 54,425 molecules at an intron | 173 introns of 130 genes, and 50,127 of 54,425 | holds |
| The line of `gapless_1` is that of `junction_held` | the same in every column | holds |
| The breakdown by intron has the 4 listed introns and no other, each with the nine classes once, on 36 lines, and the table of gaps by intron has the same introns | 4 introns on 36 lines, and 4 introns in the table of gaps by intron | holds |


**The ten rules** (`short/aligned.conditions.tsv`, and for the last column `short/aligned.genes.tsv`). The table has 100,269 rows, 90,582 of them with a category that counts, 54,425 pairs of a molecule and an intron that count now, and 184 introns of 134 genes that are called now. "Left" is a count that the rule leaves, and "lost" is the difference from `as_now` of this same step. A gene loses its last call when it has a called intron now and none under the rule: **[ran]**

| Rule | Rows left | Of them, rows whose category counts | Pairs of a molecule and an intron left | Lost | Introns called | Lost | Genes called | Genes that lose their last call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 100,269 | 90,582 | 54,425 | 0 | 184 | 0 | 134 | 0 |
| `aligned_5_and_boundary_aligned` | 93,249 | 83,764 | 49,856 | 4,569 | 173 | 11 | 131 | 3 |
| `aligned_5_and_junction_held` | 91,647 | 82,466 | 49,001 | 5,424 | 168 | 16 | 128 | 6 |
| `gapless_1` | 92,993 | 83,798 | 50,127 | 4,298 | 173 | 11 | 130 | 4 |
| `gapless_3` | 80,505 | 71,685 | 41,449 | 12,976 | 168 | 16 | 127 | 7 |
| `gapless_4` | 80,088 | 71,320 | 41,137 | 13,288 | 164 | 20 | 125 | 9 |
| `gapless_5` | 79,375 | 70,666 | 40,557 | 13,868 | 162 | 22 | 124 | 10 |
| `gapless_6` | 78,870 | 70,189 | 40,460 | 13,965 | 160 | 24 | 124 | 10 |
| `gapless_8` | 76,208 | 67,998 | 38,565 | 15,860 | 160 | 24 | 124 | 10 |
| `gapless_10` | 75,983 | 67,801 | 38,417 | 16,008 | 158 | 26 | 122 | 12 |


## 11. Step E, part S on the rows of run 013, as the genome stage decides today

**This step is the main result for the pairs, and the one that goes with the package as it is.** **[read]** (the specification)

### What the first two commands printed

The comparison printed, on standard error (`provenance/run-logs/E.compare.txt`): **[ran]**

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

**Every line that the second command, `same_as_run_012.py --before`, printed,** on standard output (`provenance/run-logs/E.same.out.txt`): **[ran]**

```
holds: the 11 conditions of $C/docs/dev/run-reports/013/short/aligned have the same line in short/aligned.run013
not compared: $C/docs/dev/run-reports/013/short/aligned has no intron table
holds: the two tables of kinds are the same, byte for byte
holds: the line of gapless_1 is that of junction_held
holds: each of gapless_1, gapless_3, gapless_4, gapless_5, gapless_6, gapless_8, gapless_10 leaves no more than the one before it
holds: gapless_5 leaves no more than aligned_5_and_junction_held
holds: the breakdown has all 100269 rows and the molecules that count now, and its two classes that pass aligned_5_and_junction_held are the rows that it leaves
holds: the table of genes has the introns and the genes of all 18 conditions
holds: at each of the 1018 introns a longer stretch leaves no more molecules
holds: the table of gaps has the rows that count of its two classes, and no run ends at a clip
holds: each of the 4 listed introns has the 9 classes once, on 36 lines, and they add up to its molecules
```

and on standard error (`provenance/run-logs/E.same.txt`, which is empty): **[ran]**


The report of run 013 has no intron table of the comparison, and the script says that it did not compare one. **[ran]**

**Known beforehand, step E.** The numbers that the specification gives, set beside the tables: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| The breakdown has all 100,269 rows | 100,269 rows in `short/aligned.run013.breakdown.tsv`, and 100,269 in the table of conditions | holds |
| `as_now` leaves 184 introns of 134 genes, and 54,447 of 54,447 molecules at an intron | 184 introns of 134 genes, and 54,447 of 54,447 | holds |
| `aligned_5_and_boundary_aligned` leaves 173 introns of 131 genes, and 49,856 of 54,447 molecules at an intron | 173 introns of 131 genes, and 49,856 of 54,447 | holds |
| `aligned_5_and_junction_held` leaves 168 introns of 128 genes, and 49,001 of 54,447 molecules at an intron | 168 introns of 128 genes, and 49,001 of 54,447 | holds |
| The breakdown by intron has the 4 listed introns and no other, each with the nine classes once, on 36 lines, and the table of gaps by intron has the same introns | 4 introns on 36 lines, and 4 introns in the table of gaps by intron | holds |

`as_now` has 22 more molecules at an intron in step E than in step D; the specification says 22: holds. **[ran]**


### The third command: the prediction for steps D and E

**Every line that the third command, `same_as_run_012.py --gapless-as`, printed,** on standard output (`provenance/run-logs/E.gapless_as.out.txt`): **[ran]**

```
holds: each of the 7 gapless conditions leaves in short/aligned.run013 what it leaves in short/aligned, and loses 22 more molecules, as many as count now more
```

and on standard error (`provenance/run-logs/E.gapless_as.txt`, which is empty): **[ran]**


**The prediction holds.** The specification gives it as inferred and not known: each `gapless_K` leaves the same rows that count, molecules, introns, and genes in steps D and E, and loses in step E as many more molecules as count now more. The command ended with status 0 and printed the one line above. The table of step E beside step D, at the end of this section, has the numbers. **[ran]**


### The ten rules

**The ten rules** (`short/aligned.run013.conditions.tsv`, and for the last column `short/aligned.run013.genes.tsv`). The table has 100,269 rows, 90,619 of them with a category that counts, 54,447 pairs of a molecule and an intron that count now, and 184 introns of 134 genes that are called now. "Left" is a count that the rule leaves, and "lost" is the difference from `as_now` of this same step. A gene loses its last call when it has a called intron now and none under the rule: **[ran]**

| Rule | Rows left | Of them, rows whose category counts | Pairs of a molecule and an intron left | Lost | Introns called | Lost | Genes called | Genes that lose their last call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 100,269 | 90,619 | 54,447 | 0 | 184 | 0 | 134 | 0 |
| `aligned_5_and_boundary_aligned` | 93,249 | 83,764 | 49,856 | 4,591 | 173 | 11 | 131 | 3 |
| `aligned_5_and_junction_held` | 91,647 | 82,466 | 49,001 | 5,446 | 168 | 16 | 128 | 6 |
| `gapless_1` | 92,993 | 83,798 | 50,127 | 4,320 | 173 | 11 | 130 | 4 |
| `gapless_3` | 80,505 | 71,685 | 41,449 | 12,998 | 168 | 16 | 127 | 7 |
| `gapless_4` | 80,088 | 71,320 | 41,137 | 13,310 | 164 | 20 | 125 | 9 |
| `gapless_5` | 79,375 | 70,666 | 40,557 | 13,890 | 162 | 22 | 124 | 10 |
| `gapless_6` | 78,870 | 70,189 | 40,460 | 13,987 | 160 | 24 | 124 | 10 |
| `gapless_8` | 76,208 | 67,998 | 38,565 | 15,882 | 160 | 24 | 124 | 10 |
| `gapless_10` | 75,983 | 67,801 | 38,417 | 16,030 | 158 | 26 | 122 | 12 |


**What `gapless_5` takes beyond `aligned_5_and_junction_held`** (`short/aligned.run013.introns.tsv` and `short/aligned.run013.genes.tsv`): 6 introns that the second keeps called and the first does not, and 4 genes that have a call under the second and none under the first. In pairs of a molecule and an intron, `aligned_5_and_junction_held` leaves 49,001 and `gapless_5` leaves 40,557, which is 8,444 fewer. In rows that count, 82,466 and 70,666. **[ran]**

Where those 8,444 fewer pairs are: 87 introns of the 1,018 of the table have fewer molecules under `gapless_5` than under `aligned_5_and_junction_held`. The five with the largest difference, called or not: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules that count now | Under `aligned_5_and_junction_held` | Under `gapless_5` | Fewer | Of the 8,444 | Called now | Called under `aligned_5_and_junction_held` | Called under `gapless_5` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,348 | 7,340 | 0 | 7,340 | 86.9% | yes | yes | no |
| `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 919 | 469 | 6 | 463 | 5.5% | yes | yes | no |
| `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 438 | 215 | 9 | 206 | 2.4% | yes | yes | no |
| `Dmel_CR40596` | `NW_007931121.1` | 19,586 | 22,815 | 12,131 | 11,986 | 11,869 | 117 | 1.4% | yes | yes | yes |
| `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 83 | 75 | 0 | 75 | 0.9% | yes | yes | no |

Each such intron, with its molecules under both. An intron is called with ten molecules or more: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules that count now | Under `aligned_5_and_junction_held` | Under `gapless_3` | Under `gapless_4` | Under `gapless_5` | The gene keeps another call under `gapless_5` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 83 | 75 | 0 | 0 | 0 | no |
| `Dmel_CG31072` | `NT_033777.3` | 26,843,917 | 26,846,941 | 20 | 20 | 0 | 0 | 0 | yes |
| `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 919 | 469 | 23 | 8 | 6 | no |
| `Dmel_CG32767` | `NC_004354.4` | 5,078,027 | 5,078,120 | 27 | 27 | 1 | 0 | 0 | yes |
| `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 438 | 215 | 10 | 9 | 9 | no |
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,348 | 7,340 | 110 | 1 | 0 | no |


### The breakdown

**The breakdown, for a K of 5** (`short/aligned.run013.breakdown.tsv`). A row has one class. A molecule at an intron is `gapless` when one of its rows that count is, `mixed` when its rows that count are of more than one failing class, and `left_out` when none of its rows counts: **[ran]**

| Class | Rows | Rows whose category counts | Pairs of a molecule and an intron |
|---|---:|---:|---:|
| `gapless` | 79,375 | 70,666 | 40,557 |
| `crossed` | 3,705 | 3,673 | 2,523 |
| `one_boundary_base` | 1,969 | 1,850 | 808 |
| `no_boundary_base` | 0 | 0 | 0 |
| `inserted_at_boundary` | 1,602 | 1,298 | 842 |
| `inadequate_flank` | 1,346 | 1,332 | 1,065 |
| `gap_beside` | 12,272 | 11,800 | 8,273 |
| `mixed` | 0 | 0 | 379 |
| `left_out` | 0 | 0 | 3,847 |
| all | 100,269 | 90,619 | 58,294 |

**Apart: 3,847 pairs of a molecule and an intron are `left_out`.** Such a molecule did not lose support under a rule: it has none now. They are in no count of a rule. **[ran]**

Of the 54,447 pairs that count now, 40,557 are `gapless` (74.5%) and 13,890 are not. Of those 13,890, **the class `gap_beside` holds the most: 8,273 (59.6%)**, which is more than half of them. The others: `crossed` 2,523 (18.2%), `inadequate_flank` 1,065 (7.7%), `inserted_at_boundary` 842 (6.1%), `one_boundary_base` 808 (5.8%), `mixed` 379 (2.7%). **[ran]**


### The gaps

**The gaps** (`short/aligned.run013.gaps.tsv`, 63 lines): the rows that count of the classes `inadequate_flank` (1,332 rows) and `gap_beside` (11,800 rows), each row once, by the side with the shorter run. `left` and `right` are on the transcript. A row whose two runs are the same is a `tie`, and is given apart below. No run ends at clipped bases or at the end of an alignment. **[ran]**

By side: **[ran]**

| Class | Rows that count | Shorter run on the `left` | On the `right` | `tie` |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 1,332 | 1,224 | 105 | 3 |
| `gap_beside` | 11,800 | 11,523 | 276 | 1 |

What ends the shorter run, for the rows that are no tie: **[ran]**

| Class | Rows with one shorter run | Ended by an insertion (`I`) | By a deletion (`D`) | By a skip (`N`) |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 1,329 | 0 (0.0%) | 1,329 (100.0%) | 0 (0.0%) |
| `gap_beside` | 11,799 | 11,047 (93.6%) | 752 (6.4%) | 0 (0.0%) |

Its length, in reference bases for a deletion or a skip and in read bases for an insertion. Lengths above 10 are `11+`: **[ran]**

| Class | Ends with | Length 1 | Length 2 | Length 3 | Length 4 | Length 5 | Length 6 | Length 7 | Length 8 | Length 9 | Length 11+ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `D` | 0 | 0 | 0 | 0 | 0 | 31 | 41 | 1 | 425 | 831 |
| `gap_beside` | `I` | 603 | 0 | 10,322 | 23 | 0 | 0 | 0 | 0 | 99 | 0 |
| `gap_beside` | `D` | 302 | 98 | 29 | 307 | 16 | 0 | 0 | 0 | 0 | 0 |

Its distance from the junction (`run`: the transcript bases next to the junction on that side that the record aligns in one stretch, so a run of 0 means that the gap lies at the base at the junction itself, which a row of these two classes cannot have, and a run of 2 that two bases are aligned before the gap): **[ran]**

| Class | Ends with | Run 1 | Run 2 | Run 3 | Run 4 |
|---|---|---:|---:|---:|---:|
| `inadequate_flank` | `D` | 475 | 51 | 198 | 605 |
| `gap_beside` | `I` | 10,327 | 579 | 131 | 10 |
| `gap_beside` | `D` | 399 | 278 | 36 | 39 |

`short_side`, the side with fewer than five aligned bases in the window, which need not be the side with the shorter run. All rows of the two classes, ties too: **[ran]**

| Class | Short side `left` | `right` | `both` | neither (`.`) |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 1,226 | 105 | 1 | 0 |
| `gap_beside` | 0 | 0 | 0 | 11,800 |

**The ties:** 4 rows have two runs of the same length. What ends each, the left one first, over all lengths of the gaps: **[ran]**

| Class | What ends the left run / the right run | Both runs | Rows that count |
|---|---|---:|---:|
| `gap_beside` | `I/I` | 1 | 1 |
| `inadequate_flank` | `D/I` | 1 | 3 |


### The four introns of the draw that have rows on the pairs

The three of step C of run 014 and the joint intron of its step D, in the groups of the draw, which stay apart. **[read]** (the specification)

### Of the twelve of the draw, the one with rows here, on the pairs of ISO1, rows of run 013

The molecules that each rule leaves at the intron (`short/aligned.run013.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 842 | `CG40196` | `boundary` | 120 | 120 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`short/aligned.run013.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 842 | `CG40196` | 0 | 0 | 120 | 0 | 0 | 0 | 0 | 0 | 0 | 120 | 120 |

#### Line 842: `CG40196`, `draw`, stratum `boundary`

`NT_033778.4`, 1,516,662 to 1,521,331. 120 molecules, of which 120 count now and 0 are `left_out`. Of the 120: 0 `gapless`, and of the others 120 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`short/aligned.run013.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 656 | 0 |
| all | 656 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

### The one joint failure, on the pairs of ISO1, rows of run 013

The molecules that each rule leaves at the intron (`short/aligned.run013.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 669 | `CG32602` | `joint` | 599 | 595 | 0 | 0 | 161 | 160 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`short/aligned.run013.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 669 | `CG32602` | 0 | 387 | 38 | 0 | 0 | 115 | 0 | 55 | 4 | 599 | 595 |

#### Line 669: `CG32602`, `singleton`, stratum `joint`

`NC_004354.4`, 14,282,191 to 14,282,248. 599 molecules, of which 595 count now and 4 are `left_out`. Of the 595: 0 `gapless`, and of the others 387 `crossed`, 115 `inadequate_flank`, 55 `mixed`, 38 `one_boundary_base`. Under `gapless_3` 160, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`short/aligned.run013.intron_gaps.tsv`, 9 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 523 | 1 |
| `one_boundary_base` | 53 | 0 |
| `inadequate_flank` | 174 | 6 |
| all | 750 | 7 |

**Where the nearest gap lies,** for the 174 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 3 | 173 | 99.4% |
| `inadequate_flank` | `left` | `D` | 2 | 1 | 0.6% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 11+ | 3 | 5+ | `left` | 173 | 160 |
| `inadequate_flank` | `left` | `D` | 9 | 2 | 4 | `both` | 1 | 1 |

**Apart: the 6 rows of the two classes whose category does not count.** They supply nothing, and their molecules are added to those of no rule: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows whose category does not count |
|---|---|---|---|---:|
| `inadequate_flank` | `left` | `D` | 3 | 6 |

### The two targeted introns, on the pairs of ISO1, rows of run 013

The molecules that each rule leaves at the intron (`short/aligned.run013.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 480 | `CG2033` | `boundary` | 58 | 58 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 533 | `CG3019` | `boundary` | 46 | 46 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`short/aligned.run013.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 480 | `CG2033` | 0 | 0 | 57 | 0 | 0 | 0 | 0 | 1 | 0 | 58 | 58 |
| 533 | `CG3019` | 0 | 0 | 46 | 0 | 0 | 0 | 0 | 0 | 0 | 46 | 46 |

#### Line 480: `CG2033`, `targeted`, stratum `boundary`

`NC_004354.4`, 13,337,540 to 13,337,602. 58 molecules, of which 58 count now and 0 are `left_out`. Of the 58: 0 `gapless`, and of the others 57 `one_boundary_base`, 1 `mixed`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`short/aligned.run013.intron_gaps.tsv`, 2 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 83 | 0 |
| `gap_beside` | 1 | 0 |
| all | 84 | 0 |

**Where the nearest gap lies,** for the 1 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `D` | 1 | 1 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `D` | 4 | 1 | 5+ | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 533: `CG3019`, `targeted`, stratum `boundary`

`NC_004354.4`, 1,033,408 to 1,040,986. 46 molecules, of which 46 count now and 0 are `left_out`. Of the 46: 0 `gapless`, and of the others 46 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`short/aligned.run013.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 124 | 0 |
| all | 124 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**


### The sites of run report 014, and the joint intron

**The sites of run report 014** (`docs/dev/run-reports/014/short/inspect.sites.tsv` and `docs/dev/run-reports/014/short/joint.sites.tsv`), each with the molecules that every one of the ten rules leaves there (`short/aligned.run013.introns.tsv`). A site is `drawn`, `candidate`, or `context` as run 014 named it, and the offsets are its start and its end less those of the drawn intron. The molecules of every site here are as many as run 014 counted there. "(not called)" marks a count under ten, or a site that is not informative. The column of molecules has every molecule with a row at the site, whether it counts or not. **No form is named as the copied one.** The table: **[ran]**

| Line | Gene | Relation in run 014 | Site start | Site end | Start offset | End offset | Molecules | Called now | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 842 | `CG40196` | `drawn` | 1,516,662 | 1,521,331 | 0 | 0 | 120 | yes | 120 | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) |
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | -1160 | -98 | 56 | yes | 56 | 56 | 56 | 56 | 56 | 56 | 56 | 56 | 56 | 56 |
| 480 | `CG2033` | `drawn` | 13,337,540 | 13,337,602 | 0 | 0 | 58 | yes | 58 | 1 (not called) | 1 (not called) | 1 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | 0 | 4 | 59 | yes | 59 | 59 | 59 | 59 | 59 | 59 | 59 | 59 | 59 | 59 |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,610 | 0 | 8 | 38 | yes | 38 | 38 | 1 (not called) | 1 (not called) | 1 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | -6 | -5 | 46 | yes | 46 | 46 | 46 | 46 | 46 | 46 | 46 | 46 | 46 | 46 |
| 533 | `CG3019` | `drawn` | 1,033,408 | 1,040,986 | 0 | 0 | 46 | yes | 46 | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) |
| 669 | `CG32602` | `drawn` | 14,282,191 | 14,282,248 | 0 | 0 | 599 | yes | 595 | 0 (not called) | 0 (not called) | 161 | 160 | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) | 0 (not called) |


### Step E beside step D

**Step E less step D, for each of the ten rules.** The two steps have two baselines: `as_now` of step D is the rows of run 010, and `as_now` of step E is the rows of run 013. **"Left" is a count that the rule leaves, and it is set beside the same count of the other step. "Lost" is a loss from the `as_now` of the same step,** so a difference in what is lost can come from the baseline alone: **[ran]**

| Rule | Rows that count, left: D | E | E less D | Molecules at an intron, left: D | E | E less D | Molecules lost from `as_now` of the step: D | E | E less D | Introns called, left: D | E | E less D | Introns lost: D | E | E less D | Genes called, left: D | E | E less D |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 90,582 | 90,619 | +37 | 54,425 | 54,447 | +22 | 0 | 0 | +0 | 184 | 184 | +0 | 0 | 0 | +0 | 134 | 134 | +0 |
| `aligned_5_and_boundary_aligned` | 83,764 | 83,764 | +0 | 49,856 | 49,856 | +0 | 4,569 | 4,591 | +22 | 173 | 173 | +0 | 11 | 11 | +0 | 131 | 131 | +0 |
| `aligned_5_and_junction_held` | 82,466 | 82,466 | +0 | 49,001 | 49,001 | +0 | 5,424 | 5,446 | +22 | 168 | 168 | +0 | 16 | 16 | +0 | 128 | 128 | +0 |
| `gapless_1` | 83,798 | 83,798 | +0 | 50,127 | 50,127 | +0 | 4,298 | 4,320 | +22 | 173 | 173 | +0 | 11 | 11 | +0 | 130 | 130 | +0 |
| `gapless_3` | 71,685 | 71,685 | +0 | 41,449 | 41,449 | +0 | 12,976 | 12,998 | +22 | 168 | 168 | +0 | 16 | 16 | +0 | 127 | 127 | +0 |
| `gapless_4` | 71,320 | 71,320 | +0 | 41,137 | 41,137 | +0 | 13,288 | 13,310 | +22 | 164 | 164 | +0 | 20 | 20 | +0 | 125 | 125 | +0 |
| `gapless_5` | 70,666 | 70,666 | +0 | 40,557 | 40,557 | +0 | 13,868 | 13,890 | +22 | 162 | 162 | +0 | 22 | 22 | +0 | 124 | 124 | +0 |
| `gapless_6` | 70,189 | 70,189 | +0 | 40,460 | 40,460 | +0 | 13,965 | 13,987 | +22 | 160 | 160 | +0 | 24 | 24 | +0 | 124 | 124 | +0 |
| `gapless_8` | 67,998 | 67,998 | +0 | 38,565 | 38,565 | +0 | 15,860 | 15,882 | +22 | 160 | 160 | +0 | 24 | 24 | +0 | 124 | 124 | +0 |
| `gapless_10` | 67,801 | 67,801 | +0 | 38,417 | 38,417 | +0 | 16,008 | 16,030 | +22 | 158 | 158 | +0 | 26 | 26 | +0 | 122 | 122 | +0 |

In what is left, the two steps differ under `as_now`, and under no other of the ten. In molecules lost, step E less step D is +0 under `as_now`, +22 under `aligned_5_and_boundary_aligned`, +22 under `aligned_5_and_junction_held`, +22 under `gapless_1`, +22 under `gapless_3`, +22 under `gapless_4`, +22 under `gapless_5`, +22 under `gapless_6`, +22 under `gapless_8`, +22 under `gapless_10`. **[ran]**

The two tables of introns have the same 1,018 introns in the same order: yes. Every intron has the same call under each of the ten rules in both steps: yes. 2 introns have another count of molecules under one of the ten rules: **[ran]**

| Gene | Contig | Intron start | Intron end | Rule | Molecules left in step D | In step E |
|---|---|---:|---:|---|---:|---:|
| `Dmel_CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | `as_now` | 1,328 | 1,340 |
| `Dmel_CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | `as_now` | 585 | 595 |


## 12. Step F: resources

Wall time and maximum resident set size of every `samtools` and `python` command, each under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | `samtools view` of `TX_BAM` | 53.46 | 12,672 | 0.01 | 0 | `provenance/time/A.samtools_view.time` |
| A | `aligned_at_junction.py records`, part L | 53.76 | 1,350,172 | 1.29 | 0 | `provenance/time/A.records.time` |
| B | `aligned_at_junction.py compare`, part L | 16.10 | 1,850,620 | 1.76 | 0 | `provenance/time/B.compare.time` |
| B | `same_as_run_012.py`, part L | 0.11 | 19,584 | 0.02 | 0 | `provenance/time/B.same.time` |
| C | `samtools view` of `bam/transcripts.bam` of run 010 | 158.36 | 9,792 | 0.01 | 0 | `provenance/time/C.samtools_view.time` |
| C | `aligned_at_junction.py records`, part S | 158.42 | 244,604 | 0.23 | 0 | `provenance/time/C.records.time` |
| D | `aligned_at_junction.py compare`, rows of run 010 | 3.75 | 399,952 | 0.38 | 0 | `provenance/time/D.compare.time` |
| D | `same_as_run_012.py`, step D | 0.08 | 17,664 | 0.02 | 0 | `provenance/time/D.same.time` |
| E | `aligned_at_junction.py compare`, rows of run 013 | 3.78 | 400,084 | 0.38 | 0 | `provenance/time/E.compare.time` |
| E | `same_as_run_012.py --before`, step E | 0.07 | 16,512 | 0.02 | 0 | `provenance/time/E.same.time` |
| E | `same_as_run_012.py --gapless-as`, step E | 0.05 | 13,440 | 0.01 | 0 | `provenance/time/E.gapless_as.time` |

By step. The two commands of a pipe run at the same time, so a step with a pipe has the longer of the two as its time, and the peak is that of the one command with the highest: **[ran]**

| Step | Wall time, seconds | Peak memory, GiB |
|---|---:|---:|
| A | 53.8 | 1.29 |
| B | 16.2 | 1.76 |
| C | 158.4 | 0.23 |
| D | 3.8 | 0.38 |
| E | 3.9 | 0.38 |

**The two records tables,** which stay on scratch. Each has a header and one line for a row of its evidence table: **[ran]**

| Table | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `long/records.tsv` | 72,557,396 | 673,273 | `d1d3973e332725a00687663a02f9799ba6d85d533f0ac1ff485e60f21289e5d6` |
| `short/records.tsv` | 10,005,233 | 100,270 | `acb0e767db54d69a2a4799e50a2cb0d23e07dbaf7967266a6db2e854b87df41e` |

The tables of introns and of junctions, which go into the folder if they are under 5 MB (taken here as 5,000,000 bytes): **[ran]**

| Table | Bytes | Lines |  |
|---|---:|---:|---|
| `long/aligned.introns.tsv` | 203,155 | 1,414 | under 5 MB: in the folder |
| `long/aligned.junctions.tsv` | 500,665 | 3,197 | under 5 MB: in the folder |
| `short/aligned.introns.tsv` | 148,002 | 1,019 | under 5 MB: in the folder |
| `short/aligned.junctions.tsv` | 313,178 | 2,403 | under 5 MB: in the folder |
| `short/aligned.run013.introns.tsv` | 148,002 | 1,019 | under 5 MB: in the folder |
| `short/aligned.run013.junctions.tsv` | 313,178 | 2,403 | under 5 MB: in the folder |


## 13. Known limits

- **[read]** No truth. A rule that leaves fewer calls is not more right for that. (the specification)
- **[read]** A gap in an alignment can come from the molecule, from an error of the read, or from where the aligner placed it. The run counts gaps and does not say which. (the specification)
- **[read]** `gapless_K` allows substitutions. It asks nothing of the bases themselves. (the specification)
- **[read]** The K are seven values. Nothing between them and nothing above 10 is measured, and the window of the evidence stage stays at ten bases. (the specification)
- **[read]** The classes of the breakdown are for a K of 5 and are tested in one order: a row that is crossed is `crossed` whatever else it does. A row has one class. (the specification)
- **[read]** The tables of gaps give lengths above 10 as `11+` and no length of clipped bases. The exact values are in the records tables on scratch. (the specification)
- **[read]** A row of the evidence stage covers ten transcript bases on each side, so an alignment that ends within ten bases of a junction has no row and is in no table. (the specification)
- **[read]** Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did. (the specification)
- **[read]** The conditions are applied after the genome stage, to its rows. A rule in the package would be applied at one place, and that place is not chosen here. (the specification)
- **[inferred]** The sentences of this report on a class that "holds the most" are made by a script from the tables. They say which count is the largest and whether it is more than half, and nothing on why.

## 14. Files

In `docs/dev/run-reports/015/`: **[ran]**

| Path | What it is |
|---|---|
| `015-report.md` | This report |
| `long/aligned.conditions.tsv`, `.breakdown.tsv`, `.gaps.tsv`, `.intron_breakdown.tsv`, `.intron_gaps.tsv`, `.genes.tsv`, `.kinds.tsv`, `.summary.json`, `.introns.tsv`, `.junctions.tsv` | Step B, part L |
| `short/aligned.` and the same ten endings | Step D, the rows of run 010 |
| `short/aligned.run013.` and the same ten endings | Step E, the rows of run 013 |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of the tables that stay on scratch |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package lists of the two environments |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

No BAM or SAM file and no records table is in the folder, and no table of it has a read name. **[ran]**

The tables that stay on scratch, 2 files, 82,562,629 bytes (`left-on-cluster.tsv`). The two records tables hold the read names of every row: **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run015/work/long/records.tsv` | 72,557,396 | 673,273 | `d1d3973e332725a00687663a02f9799ba6d85d533f0ac1ff485e60f21289e5d6` |
| `/scratch/rranallo-benavidez/retrodetector-work/run015/work/short/records.tsv` | 10,005,233 | 100,270 | `acb0e767db54d69a2a4799e50a2cb0d23e07dbaf7967266a6db2e854b87df41e` |


Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
