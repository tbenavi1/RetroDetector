# Run report 014: the review agent's draw of run 012, molecule by molecule

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/014-the-review-agents-draw-of-run-012.md`

**All of it ran: part L (steps A and B), step C, and step D.** Every input was verified first, and no step stopped. **[ran]**

**This run measures no accuracy and decides nothing.** Nobody knows where these reads came from, and the script assigns no origin to a molecule. It aligned nothing: it read tables and alignments that runs 001, 006, 009, 010, and 012 made. No condition is chosen from it. **[read]** (the specification)

**No gene was looked up, and no read of Tan et al. was touched** (section 3). **[ran]**

**The twelve of the draw, the one joint failure, and the two targeted introns are three things, and stay apart in this report.** Step D, the joint intron on the pairs of ISO1, is a fourth and is apart from all three. **[read]** (the specification)

Commit: `d1b647c4a9cf2922e2da761988fcf4003790d82a` on `dev`, the merge of pull request 53, in a new clone. It contains the specification, `docs/dev/run-specs/014/inspect_draw.py`, and `docs/dev/run-specs/014/draw.tsv` (pull request 52, merged as `874b62b`), and run report 013 (pull request 53). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

## 1. Anything surprising, and the results in short

**Nothing surprising.** Every statement that the specification says is known beforehand holds, in all three steps that have such statements. No step stopped. **[ran]**

**Two things that the specification does not name beforehand, for whoever reads the tables.** First, on the long reads, some molecules have very many rows at one junction: line 661 (`CG32580`, `draw`, `underhalf`) has 23,791 rows of 616 molecules, 344 of its molecules are `mixed`, and its 5 examples have between 6 and 75 rows at the drawn intron each; line 669 (`CG32602`, `singleton`, `joint`) has 12,561 rows of 162 molecules, 146 of its molecules are `mixed`, and its 5 examples have between 2 and 142 rows at the drawn intron each. In the examples of these introns every row is of a transcript record of its own. At the other 13 introns a molecule has under ten rows on average. So at these introns "by molecule" and "by row" are far apart, and the pattern of a molecule is mostly `mixed`. **[ran]**

Second, the ties: on the long reads, 165 of the 165 molecules of `CG2033` (targeted) that are not direct at the drawn intron are direct at both candidates; on the pairs of ISO1, 38 of the 57 molecules of `CG2033` (targeted) that are not direct at the drawn intron are direct at both candidates. The script does not break a tie, and neither does this report. **[ran]**

The three things of the draw stay apart below: the twelve of the draw, the one joint failure, and the two targeted introns. The targeted two were chosen for what was already seen of them, and say nothing about how often anything happens. **[read]** (the specification)

**1. The twelve of the draw, part L.** The molecules by class and the pattern with the most molecules (sections 7 to 9 have every pattern, the rows, the placement, and the examples): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 732 | `CG33236` | cross | 15 | 15 | 1 | 6 | 8 | 0 | 0 | `crossed`: lacks `both`, crossed by `D`, gap 84, inserted 0, flank 0 | 8 (53.3%) |
| 184 | `CG12819` | cross | 155 | 155 | 0 | 0 | 155 | 0 | 0 | `crossed`: lacks `both`, crossed by `D`, gap 313, inserted 0, flank 0 | 155 (100.0%) |
| 1345 | `CG8799` | cross | 58 | 58 | 0 | 0 | 58 | 0 | 0 | `crossed`: lacks `both`, crossed by `D`, gap 471, inserted 0, flank 0 | 58 (100.0%) |
| 842 | `CG40196` | boundary | 376 | 376 | 0 | 374 | 2 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 5, inserted 0, flank 5+ | 373 (99.2%) |
| 848 | `CG4021` | boundary | 107 | 107 | 0 | 107 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 3, inserted 0, flank 5+ | 107 (100.0%) |
| 603 | `CG31668` | boundary | 148 | 148 | 1 | 147 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 1, inserted 0, flank 5+ | 145 (98.0%) |
| 648 | `CG32506` | flank | 190 | 190 | 0 | 0 | 0 | 190 | 0 | `other`: lacks `none`, crossed by `.`, gap 0, inserted 0, flank 4 | 189 (99.5%) |
| 693 | `CG32744` | flank | 184 | 173 | 0 | 0 | 4 | 169 | 11 | `other`: lacks `none`, crossed by `.`, gap 0, inserted 0, flank 3 | 168 (91.3%) |
| 159 | `CG12359` | flank | 179 | 179 | 0 | 0 | 167 | 12 | 0 | `crossed`: lacks `both`, crossed by `D`, gap 201, inserted 0, flank 0 | 158 (88.3%) |
| 661 | `CG32580` | underhalf | 616 | 616 | 265 | 0 | 351 | 0 | 0 | `mixed` | 216 (35.1%) |
| 335 | `CG1651` | underhalf | 492 | 492 | 224 | 0 | 155 | 113 | 0 | `direct`: lacks `none`, crossed by `.`, gap 0, inserted 0, flank 5+ | 224 (45.5%) |
| 148 | `CG12101` | underhalf | 335 | 335 | 139 | 196 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 1, inserted 0, flank 5+ | 194 (57.9%) |

None of the twelve has another qualifying site with rows in these tables, so question 2 has no answer for them. **[ran]**

**2. The one joint failure, part L.** The molecules by class and the pattern with the most molecules (sections 7 to 9 have every pattern, the rows, the placement, and the examples): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 669 | `CG32602` | joint | 162 | 162 | 4 | 1 | 151 | 6 | 0 | `mixed` | 146 (90.1%) |

Of its 162 molecules, 21 have five aligned bases on each side on a row, 157 both boundary bases on a row, and 17 each on another row and both on none. It has no other site. **[ran]**

**3. The two targeted introns, part L.** The molecules by class and the pattern with the most molecules (sections 7 to 9 have every pattern, the rows, the placement, and the examples): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 480 | `CG2033` | boundary | 166 | 166 | 1 | 164 | 1 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 4, inserted 0, flank 5+ | 164 (98.8%) |
| 533 | `CG3019` | boundary | 142 | 142 | 0 | 142 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 1, inserted 0, flank 5+ | 142 (100.0%) |

`CG2033`: of the 165 molecules that are not direct at the drawn intron, 165 also meet the direct criterion at a candidate, 165 at a candidate without an inserted base, and 165 at more than one candidate (a tie, which is not broken). **[ran]**

`CG3019`: of the 142 molecules that are not direct at the drawn intron, 77 also meet the direct criterion at a candidate, 77 at a candidate without an inserted base, and 0 at more than one candidate. **[ran]**

**4. Step C, the three introns that are also lost on the pairs of ISO1** (one of the draw and the two targeted ones; the rows of run 010): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 842 | `CG40196` | boundary | 120 | 120 | 0 | 120 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 5, inserted 0, flank 5+ | 120 (100.0%) |
| 480 | `CG2033` | boundary | 58 | 58 | 1 | 57 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 4, inserted 0, flank 5+ | 57 (98.3%) |
| 533 | `CG3019` | boundary | 46 | 46 | 0 | 46 | 0 | 0 | 0 | `possible_shift`: lacks `before`, crossed by `.`, gap 1, inserted 0, flank 5+ | 46 (100.0%) |

All three have the same pattern with the most molecules on the pairs as on the long reads, each within its sample. **[ran]**

`CG2033` on the pairs: of the 57 pairs that are not direct at the drawn intron, 57 also meet the direct criterion at a candidate, 57 at a candidate without an inserted base, and 38 at more than one candidate (a tie, which is not broken). **[ran]**

`CG3019` on the pairs: of the 46 pairs that are not direct at the drawn intron, 44 also meet the direct criterion at a candidate, 44 at a candidate without an inserted base, and 0 at more than one candidate. **[ran]**

Of the rows that run 013 changed, 0 are at one of these three introns. **[ran]**

**5. Step D, apart from all three: the joint intron on the pairs of ISO1** (the rows of run 010): **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` | `crossed` | `other` | `left_out` | The pattern with the most molecules | Its molecules |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 669 | `CG32602` | joint | 599 | 585 | 0 | 0 | 426 | 159 | 14 | `crossed`: lacks `both`, crossed by `D`, gap 21, inserted 0, flank 0 | 424 (70.8%) |

Of its 599 pairs, 0 have five aligned bases on each side on a row, 161 both boundary bases on a row, and 0 each on another row and both on none. 13 of the rows that run 013 changed are at it, of 13 molecules. **[ran]**

This run measures no accuracy and decides nothing. A molecule that also meets the direct criterion at a candidate has a record that meets it at that other annotated junction, and that says nothing about where the molecule came from. **[read]** (the specification)


## 2. Code, tools, and environment

- Commit `d1b647c4a9cf2922e2da761988fcf4003790d82a` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run014/RetroDetector`. `git log` of the clone has the merges of pull requests 52 (`874b62b`) and 53 (`d1b647c`). **[ran]**
- The checkout was clean before and after: `git status --porcelain` printed nothing in the setup job and after each of the four jobs, and no ignored file was in it either (`provenance/environment/versions.txt`, and the `*.checkout-status.*` and `*.checkout-ignored.*` files of `provenance/run-logs/`, which are empty). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16, and samtools 1.16.1 in an environment of its own, as in run 012. The package `retrodetector` is not installed: the script reads it from the checkout. **[ran]**
- `samtools --version` says `samtools 1.16.1` and `Using htslib 1.21`, as in run 012, whose environment was made by the same command. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job. The commands of the specification ran as `python`, without `-I`, so the second setting held and nothing was written into the checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit of C: d1b647c4a9cf2922e2da761988fcf4003790d82a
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

- **[ran]** **No gene was looked up.** I searched for no gene of the draw anywhere: not in a list of retrogenes, not in FlyBase, not in the literature, not in the panel of Bai et al., and not on the web. I did not open `docs/dev/truth-sets/bai-panel-curation/`. A gene in this report is the name that `draw.tsv` gives it, and what is said of an intron comes from the tables and records of this run. The script of this report prints those names and reads nothing about them.
- **[ran]** **No read of Tan et al. was touched.** No job and no command of mine in this run read a file of run 008 or anything under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The paths that the jobs read are those of section 5 and the checkout, and the job scripts name no other.
- **[ran]** **Nothing was aligned.** The run called `samtools view` on two alignment files that exist, and the script of the specification.
- **[ran]** **No base of a read is in this report or its folder, and no read name but those of the examples.** The script that put the folder together checks both (section 6, point 9).

## 4. Commands, Slurm scripts, and jobs

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). Two cores were asked for, since a pipe has two processes, and no command has an option for threads: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41722657 | `rd014_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 2 | 8G | 2026-12-11T22:09:50 | 00:02:52 | COMPLETED, 0:0 | 2611976K | `g-c-1-4-15` |
| 41722658 | `rd014_checks` | `provenance/scripts/checks.sbatch`: every input is verified | 2 | 16G | 2026-12-11T22:12:54 | 00:00:40 | COMPLETED, 0:0 | 10315132K | `g-c-1-4-15` |
| 41722659 | `rd014_part_L` | `provenance/scripts/part_L.sbatch`: steps A and B | 2 | 16G | 2026-12-11T22:13:41 | 00:00:36 | COMPLETED, 0:0 | 3943144K | `g-c-1-7-22` |
| 41722660 | `rd014_step_C` | `provenance/scripts/step_C.sbatch`: step C | 2 | 16G | 2026-12-11T22:13:41 | 00:03:20 | COMPLETED, 0:0 | 6032128K | `g-c-1-7-22` |
| 41722661 | `rd014_step_D` | `provenance/scripts/step_D.sbatch`: step D | 2 | 16G | 2026-12-11T22:13:41 | 00:03:23 | COMPLETED, 0:0 | 252952K | `g-c-1-4-15` |


`MaxRSS` of `sacct` is that of the whole batch step, and holds the file cache of the job where a job takes checksums of large files. The memory of a command is the number of `/usr/bin/time` in section 12. **[inferred]**

The job ids (`provenance/jobids.txt`): **[ran]**

```
setup=41722657
checks=41722658 (every input is verified)
part_L=41722659 (steps A and B)
step_C=41722660
step_D=41722661
```


How the jobs were submitted, from the login node. The three jobs of the steps waited for the job of the checks: **[ran]**

```sh
S0=$(sbatch --parsable hpc/scripts/setup.sbatch)
K=$(sbatch --parsable --dependency=afterok:$S0 --kill-on-invalid-dep=yes hpc/scripts/checks.sbatch)
PL=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes hpc/scripts/part_L.sbatch)
SC=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes hpc/scripts/step_C.sbatch)
SD=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes hpc/scripts/step_D.sbatch)
```

Every job script reads `provenance/scripts/common.sh` first, which sets `C`, the names of the inputs, and the `PATH`, and goes to the run directory `/scratch/rranallo-benavidez/retrodetector-work/run014/work`, which was new: **[ran]**

```sh
# Run specification 014: settings and helpers shared by the four job scripts. Sourced before the lines that the
# specification asks for, since those lines need C. Written by the HPC agent. Nothing here changes an option of
# samtools or of the script of the specification.
R=/scratch/rranallo-benavidez/retrodetector-work/run014
C=$R/RetroDetector
R1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector
RECORDS_L=/scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv
ROWS_L=/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv
TX_BAM=$R1/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam
GENOME_L=/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam
RECORDS_S=/scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv
W10=/scratch/rranallo-benavidez/retrodetector-work/run010/work
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
JOB=${SLURM_JOB_ID:-none}
echo "host=$(hostname) job=$JOB threads=$THREADS start=$(date -Is)" >&2
mkdir -p $R/work/logs
cd $R/work

said() {  # the file with the standard error of a python command: print it, and end the job if the command failed
    local code=$1 file=$2
    cat $file >&2
    if [ $code -ne 0 ]; then
        echo "the command ended with status $code; its standard error is $file" >&2
        exit $code
    fi
}

sizes() {  # path, bytes, lines, and SHA-256 of every file that this job wrote with the given prefixes
    local f
    for f in $(ls "$@" | LC_ALL=C sort); do
        printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$(wc -l < $f)" "$(sha256sum $f | cut -d ' ' -f 1)"
    done
}

need_S() {  # end the job when the job of the checks did not find the files of part S as their reports give them
    if [ "$(cat logs/part_S.inputs.txt 2> /dev/null)" != "ok" ]; then
        echo "part S is left out: $(cat logs/part_S.inputs.txt 2> /dev/null || echo 'the job of the checks wrote no result')" >&2
        exit 1
    fi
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
#SBATCH --job-name=rd014_checks
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.err
# Run specification 014: every input is verified before anything else. This job reads the inputs
# and writes logs/. It runs no step. A file of part L that is gone or differs ends the job, and no
# other job starts. A file of part S that is gone or differs is written into logs/part_S.inputs.txt,
# the job goes on, and the jobs of steps C and D end at their first line.
source /scratch/rranallo-benavidez/retrodetector-work/run014/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
S=$C/docs/dev/run-specs/014
REP12=$C/docs/dev/run-reports/012
DRAW_SUM=c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384
CHANGED=$C/docs/dev/run-reports/013/compare/rule.changed_rows.tsv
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

# the reports in the checkout that this run reads, each against its own files.sha256: the manifests of
# runs 006, 009, 010, and 012, the two tables of introns of run 012, and the changed rows of run 013.
# The report of run 001 has no files.sha256: its merged_bams.sha256 is as git gives it in a clean checkout.
: > logs/check.reports.txt
for n in 006 009 010 012 013; do
    (cd $REP/$n && sha256sum -c files.sha256) > logs/check.report$n.txt
    listed=$(wc -l < $REP/$n/files.sha256)
    held=$(grep -c ': OK$' logs/check.report$n.txt)
    echo "report $n: $listed files listed, $held hold" | tee -a logs/check.reports.txt
    if [ "$listed" -ne "$held" ]; then
        echo "the files of report $n are not those of its files.sha256" >&2
        exit 1
    fi
done
{ grep -h '^left-on-cluster.tsv: \|^long/aligned.introns.tsv: \|^short/aligned.introns.tsv: ' logs/check.report012.txt
  grep -h '^left-on-cluster.tsv: ' logs/check.report006.txt logs/check.report009.txt logs/check.report010.txt
  grep -h '^compare/rule.changed_rows.tsv: ' logs/check.report013.txt; } | tee logs/check.tables_read.txt
if [ "$(grep -c ': OK$' logs/check.tables_read.txt)" -ne 7 ] || [ "$(wc -l < logs/check.tables_read.txt)" -ne 7 ]; then
    echo "not all seven files of the reports were checked" >&2
    exit 1
fi
(cd $C && git status --porcelain -- docs/dev/run-reports/001 && git ls-files --error-unmatch docs/dev/run-reports/001/provenance/counts/merged_bams.sha256) | tee logs/check.report001.txt
if [ -f $CHANGED ]; then echo "in the checkout: $CHANGED"; else echo "not in the checkout: $CHANGED"; fi | tee logs/check.changed_rows.txt

# the draw
echo "$DRAW_SUM  $S/draw.tsv" > logs/draw.expected.sha256
sha256sum -c logs/draw.expected.sha256 | tee logs/check.draw.txt
wc -l < $S/draw.tsv | tee logs/check.draw.lines.txt
if [ "$(cat logs/check.draw.lines.txt)" -ne 16 ]; then
    echo "the draw does not have 16 lines" >&2
    exit 1
fi

# part L: four files
{ expect $REP/012/left-on-cluster.tsv $RECORDS_L
  expect $REP/009/left-on-cluster.tsv $ROWS_L
  awk -v path="${TX_BAM#$R1/}" -v full="$TX_BAM" '$2 == path {print $1 "  " full}' $REP/001/provenance/counts/merged_bams.sha256
  expect $REP/006/left-on-cluster.tsv $GENOME_L; } > logs/inputs_L.expected.sha256
cat logs/inputs_L.expected.sha256
if [ "$(wc -l < logs/inputs_L.expected.sha256)" -ne 4 ]; then
    echo "not all four files of part L have a line in a manifest" >&2
    exit 1
fi
if [ "$(head -n 1 logs/inputs_L.expected.sha256 | cut -d ' ' -f 1)" != 70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c ]; then
    echo "left-on-cluster.tsv of run report 012 does not give the digest of the specification for RECORDS_L" >&2
    exit 1
fi
sha256sum -c logs/inputs_L.expected.sha256 | tee logs/check.inputs_L.txt
if [ "$(grep -c ': OK$' logs/check.inputs_L.txt)" -ne 4 ] || [ "$(wc -l < logs/check.inputs_L.txt)" -ne 4 ]; then
    echo "not all four files of part L were checked" >&2
    exit 1
fi
# the line counts: of the file, of the manifest, and of the specification
{ printf '%s\t%s\t%s\t%s\n' $RECORDS_L "$(wc -l < $RECORDS_L)" "$(lines_of $REP/012/left-on-cluster.tsv $RECORDS_L)" 673273
  printf '%s\t%s\t%s\t%s\n' $ROWS_L "$(wc -l < $ROWS_L)" "$(lines_of $REP/009/left-on-cluster.tsv $ROWS_L)" 673273
  printf '%s\t%s\t%s\t%s\n' $GENOME_L "$(wc -l < $GENOME_L)" "$(lines_of $REP/006/left-on-cluster.tsv $GENOME_L)" 83467; } | tee logs/check.lines_L.tsv
if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_L.tsv | wc -l)" -ne 0 ]; then
    echo "a file of part L does not have the lines of its manifest and of the specification" >&2
    exit 1
fi
ls -l $RECORDS_L $ROWS_L $TX_BAM $GENOME_L > logs/inputs_L.ls.txt

# part S: four files. A failure is written down and does not end the job.
check_S() {
    local f
    { expect $REP/012/left-on-cluster.tsv $RECORDS_S
      for f in genome/iso1/iso1.genome_evidence.tsv bam/transcripts.bam genome/supporting.sam; do expect $REP/010/left-on-cluster.tsv $W10/$f; done; } > logs/inputs_S.expected.sha256
    cat logs/inputs_S.expected.sha256
    if [ "$(wc -l < logs/inputs_S.expected.sha256)" -ne 4 ]; then echo "not all four files of part S have a line in a manifest"; return 1; fi
    if [ "$(head -n 1 logs/inputs_S.expected.sha256 | cut -d ' ' -f 1)" != c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763 ]; then
        echo "left-on-cluster.tsv of run report 012 does not give the digest of the specification for RECORDS_S"; return 1
    fi
    sha256sum -c logs/inputs_S.expected.sha256 > logs/check.inputs_S.txt || true
    cat logs/check.inputs_S.txt
    if [ "$(grep -c ': OK$' logs/check.inputs_S.txt)" -ne 4 ] || [ "$(wc -l < logs/check.inputs_S.txt)" -ne 4 ]; then echo "a file of part S is gone or differs"; return 1; fi
    { printf '%s\t%s\t%s\t%s\n' $RECORDS_S "$(wc -l < $RECORDS_S)" "$(lines_of $REP/012/left-on-cluster.tsv $RECORDS_S)" 100270
      printf '%s\t%s\t%s\t%s\n' $W10/genome/iso1/iso1.genome_evidence.tsv "$(wc -l < $W10/genome/iso1/iso1.genome_evidence.tsv)" "$(lines_of $REP/010/left-on-cluster.tsv $W10/genome/iso1/iso1.genome_evidence.tsv)" 100270
      printf '%s\t%s\t%s\t%s\n' $W10/genome/supporting.sam "$(wc -l < $W10/genome/supporting.sam)" "$(lines_of $REP/010/left-on-cluster.tsv $W10/genome/supporting.sam)" 107090; } > logs/check.lines_S.tsv
    cat logs/check.lines_S.tsv
    if [ "$(awk -F '\t' '$2 != $3 || $2 != $4' logs/check.lines_S.tsv | wc -l)" -ne 0 ]; then echo "a file of part S does not have the lines of its manifest and of the specification"; return 1; fi
    ls -l $RECORDS_S $W10/genome/iso1/iso1.genome_evidence.tsv $W10/bam/transcripts.bam $W10/genome/supporting.sam > logs/inputs_S.ls.txt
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


`provenance/scripts/part_L.sbatch`, steps A and B: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd014_part_L
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.err
# Run specification 014, part L: steps A and B. The commands are those of the specification.
# Added by the HPC agent, and nothing else: common.sh, /usr/bin/time -v around every samtools and
# python command, the standard error of each python command kept in logs/ and printed, and at the
# end the path, size, line count, and SHA-256 of every file that the two steps wrote.
source /scratch/rranallo-benavidez/retrodetector-work/run014/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
S=$C/docs/dev/run-specs/014
REP12=$C/docs/dev/run-reports/012
DRAW_SUM=c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384
CHANGED=$C/docs/dev/run-reports/013/compare/rule.changed_rows.tsv
mkdir -p long short
# ---- end of the lines of the specification
begin part_L

echo "===== step A starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/A.molecules.time \
python $S/inspect_draw.py molecules --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
    --records $RECORDS_L --rows $ROWS_L \
    --introns $REP12/long/aligned.introns.tsv --out long/inspect 2> logs/A.molecules.txt || code=$?
said $code logs/A.molecules.txt
echo "step A: $SECONDS seconds" | tee -a logs/part_L.seconds.$JOB.txt

echo "===== step B starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/B.samtools_view.time samtools view $TX_BAM | /usr/bin/time -v -o logs/B.records.time python $S/inspect_draw.py records \
    --examples long/inspect.examples.tsv --genome-sam $GENOME_L --out long/inspect 2> logs/B.records.txt || code=$?
said $code logs/B.records.txt
echo "step B: $SECONDS seconds" | tee -a logs/part_L.seconds.$JOB.txt

set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes long/inspect.*; } | tee logs/sizes_and_lines.L.tsv
finish part_L
```


`provenance/scripts/step_C.sbatch`, step C in a job script of its own: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd014_step_C
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.err
# Run specification 014, step C: the three introns that are also lost on the pairs of ISO1, in a
# job script of its own. The commands are those of the specification. Added by the HPC agent, and
# nothing else: common.sh, need_S (the job ends here when the job of the checks did not find the
# files of part S as their reports give them), /usr/bin/time -v around every samtools and python
# command, the standard error of each python command kept in logs/ and printed, a line that says
# whether the table of changed rows is in the checkout, and the sizes of the files at the end.
source /scratch/rranallo-benavidez/retrodetector-work/run014/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
S=$C/docs/dev/run-specs/014
REP12=$C/docs/dev/run-reports/012
DRAW_SUM=c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384
CHANGED=$C/docs/dev/run-reports/013/compare/rule.changed_rows.tsv
mkdir -p long short
# ---- end of the lines of the specification
begin step_C
need_S

echo "===== step C starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/C.molecules.time \
python $S/inspect_draw.py molecules --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
    --shared-only --records $RECORDS_S \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $REP12/short/aligned.introns.tsv --out short/inspect 2> logs/C.molecules.txt || code=$?
said $code logs/C.molecules.txt
code=0
/usr/bin/time -v -o logs/C.samtools_view.time samtools view $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/C.records.time python $S/inspect_draw.py records \
    --examples short/inspect.examples.tsv --genome-sam $W10/genome/supporting.sam \
    --out short/inspect 2> logs/C.records.txt || code=$?
said $code logs/C.records.txt
if [ -f $CHANGED ]; then
    echo "the table of changed rows is in the checkout" | tee logs/C.changed.is_there.txt
    code=0
    /usr/bin/time -v -o logs/C.changed.time \
    python $S/inspect_draw.py changed --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
        --shared-only --changed-rows $CHANGED --out short/inspect 2> logs/C.changed.txt || code=$?
    said $code logs/C.changed.txt
else
    echo "the table of changed rows is not in the checkout: the comparison is pending" | tee logs/C.changed.is_there.txt
fi
echo "step C: $SECONDS seconds" | tee -a logs/step_C.seconds.$JOB.txt

set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/inspect.*; } | tee logs/sizes_and_lines.C.tsv
finish step_C
```


`provenance/scripts/step_D.sbatch`, step D in a job script of its own: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd014_step_D
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run014/hpc/slurm/%x-%j.err
# Run specification 014, step D: the joint intron on the pairs of ISO1, in a job script of its
# own. The commands are those of the specification. Added by the HPC agent, and nothing else:
# common.sh, need_S (the job ends here when the job of the checks did not find the files of part S
# as their reports give them), /usr/bin/time -v around every samtools and python command, the
# standard error of each python command kept in logs/ and printed, a line that says whether the
# table of changed rows is in the checkout, and the sizes of the files at the end.
source /scratch/rranallo-benavidez/retrodetector-work/run014/hpc/scripts/common.sh
# ---- the lines of the specification
set -euo pipefail
S=$C/docs/dev/run-specs/014
REP12=$C/docs/dev/run-reports/012
DRAW_SUM=c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384
CHANGED=$C/docs/dev/run-reports/013/compare/rule.changed_rows.tsv
mkdir -p long short
# ---- end of the lines of the specification
begin step_D
need_S

echo "===== step D starts $(date -Is) ====="; SECONDS=0
code=0
/usr/bin/time -v -o logs/D.molecules.time \
python $S/inspect_draw.py molecules --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
    --lines 669 --records $RECORDS_S \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $REP12/short/aligned.introns.tsv --out short/joint 2> logs/D.molecules.txt || code=$?
said $code logs/D.molecules.txt
code=0
/usr/bin/time -v -o logs/D.samtools_view.time samtools view $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/D.records.time python $S/inspect_draw.py records \
    --examples short/joint.examples.tsv --genome-sam $W10/genome/supporting.sam \
    --out short/joint 2> logs/D.records.txt || code=$?
said $code logs/D.records.txt
if [ -f $CHANGED ]; then
    echo "the table of changed rows is in the checkout" | tee logs/D.changed.is_there.txt
    code=0
    /usr/bin/time -v -o logs/D.changed.time \
    python $S/inspect_draw.py changed --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
        --lines 669 --changed-rows $CHANGED --out short/joint 2> logs/D.changed.txt || code=$?
    said $code logs/D.changed.txt
else
    echo "the table of changed rows is not in the checkout: the comparison is pending" | tee logs/D.changed.is_there.txt
fi
echo "step D: $SECONDS seconds" | tee -a logs/step_D.seconds.$JOB.txt

set +x
{ printf 'path\tbytes\tlines\tsha256\n'; sizes short/joint.*; } | tee logs/sizes_and_lines.D.tsv
finish step_D
```


## 5. Every input, verified first

All checks ran in a job of their own. The jobs of part L, step C, and step D started only after it had ended without an error. A file of part L that was gone or differed would have ended that job, and nothing else would have run. A file of part S that was gone or differed would have been written down, and steps C and D would have ended at their first line while part L ran. **[ran]**

The reports in the checkout that this run reads, each against its own `files.sha256` (`provenance/run-logs/check.reports.txt`): **[ran]**

```
report 006: 128 files listed, 128 hold
report 009: 121 files listed, 121 hold
report 010: 113 files listed, 113 hold
report 012: 80 files listed, 80 hold
report 013: 146 files listed, 146 hold
```

Among them, the manifests and tables that this run reads (`check.tables_read.txt`): **[ran]**

```
left-on-cluster.tsv: OK
long/aligned.introns.tsv: OK
short/aligned.introns.tsv: OK
left-on-cluster.tsv: OK
left-on-cluster.tsv: OK
left-on-cluster.tsv: OK
compare/rule.changed_rows.tsv: OK
```

The report of run 001 has no `files.sha256`. Its `provenance/counts/merged_bams.sha256` is a tracked file of a clean checkout: `git status --porcelain` of that folder printed nothing, and `git ls-files` names the file (`check.report001.txt`): **[ran]**

```
docs/dev/run-reports/001/provenance/counts/merged_bams.sha256
```

The draw (`draw.expected.sha256`, `check.draw.txt`, and `check.draw.lines.txt`): the SHA-256 of the specification, and 16 lines: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run014/RetroDetector/docs/dev/run-specs/014/draw.tsv: OK
16
```

The four files of part L against their manifests (`inputs_L.expected.sha256` and `check.inputs_L.txt`): `RECORDS_L` by `left-on-cluster.tsv` of run report 012, `ROWS_L` by that of run report 009, `TX_BAM` by `provenance/counts/merged_bams.sha256` of run report 001, and `GENOME_L` by `left-on-cluster.tsv` of run report 006: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam: OK
```

The digest that the manifest of run report 012 gives for `RECORDS_L` is the one that the specification gives: the job compared the two before it took a checksum. The line counts of part L (`check.lines_L.tsv`: the file, its lines, the lines of its manifest, and the lines of the specification): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv	673273	673273	673273
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv	673273	673273	673273
/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam	83467	83467	83467
```

The four files of part S against their manifests (`inputs_S.expected.sha256` and `check.inputs_S.txt`): `RECORDS_S` by `left-on-cluster.tsv` of run report 012, with the digest of the specification, and the three files of `W10` by `left-on-cluster.tsv` of run report 010: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/transcripts.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/supporting.sam: OK
```

The line counts of part S (`check.lines_S.tsv`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv	100270	100270	100270
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv	100270	100270	100270
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/supporting.sam	107090	107090	107090
```

The result that the job of the checks wrote for part S (`part_S.inputs.txt`) is `ok`, so steps C and D ran. **[ran]**

The table of the rows that run 013 changed (`check.changed_rows.txt`): `in the checkout: /scratch/rranallo-benavidez/retrodetector-work/run014/RetroDetector/docs/dev/run-reports/013/compare/rule.changed_rows.tsv`. **[ran]**


No input was missing, and none differs. The files of run 001 go from scratch on or after Friday 8 January 2027, and those of runs 006, 009, and 010 on or after 15 January, as the specification says. This run ran on 11 December 2026. **[read]** (the specification)

## 6. Deviations from the specification, and additions

1. **[ran]** **Five jobs.** The setup, the checks of the inputs, part L (steps A and B), step C, and step D. Steps C and D each have a job script of their own, as the specification asks. The three jobs of the steps ran at the same time: they read the same inputs, change none, and write files of different names.
2. **[ran]** **`/usr/bin/time -v` is around every `samtools` and every `python` command,** each side of a pipe with a record of its own.
3. **[ran]** **The standard error of each `python` command is kept in a file of `logs/` and printed.** The `|| code=$?` after a command is for that: the job prints the file and then ends with the status of the command if it is not 0. None was.
4. **[ran]** **The report of run 001 has no `files.sha256`.** Its `provenance/counts/merged_bams.sha256`, which gives the checksum of `TX_BAM`, is a tracked file of a clean checkout, and the job of the checks wrote that down. The reports of runs 006, 009, 010, 012, and 013 were each checked against their own `files.sha256`, which the specification asks for run 012 alone.
5. **[ran]** **"In the report, whole."** The tables that the specification asks for are in this folder whole, as the script wrote them. In this document the lines of `sites`, `candidates`, `patterns`, `kinds`, `placement`, and `row_pairs` are all shown, intron by intron and not as one table each. The examples and their records are shown without the column `cigar`: the transcript record of a long read has a CIGAR of up to 833 characters here, and `at_the_junction` is the part of it that the specification asks about. `inspect.summary.json` is in the folder, and its numbers are in the tables of sections 7 to 11.
6. **[ran]** **Two words of this report have a number behind them, which I chose.** "One pattern holds most molecules" means more than half of the molecules of the intron. "Nearly every molecule" means nine in ten or more. Neither is a setting of the run, and neither changes a table.
7. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The checkout, the two environments, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run014/`, as in the runs before. Everything that a step wrote is under `work/`.
8. **[ran]** **What I read outside the directories of rule 7.** To write the job scripts and the scripts of this report I read my own scripts of runs 012 and 013 (their `hpc/` folders, which are no work directories). The script of this report reads `docs/dev/run-reports/013/compare/rule.introns.tsv` in the checkout for one line of section 11, and counts no support of run 013 itself.
9. **[ran]** **Checks of the folder, as additions.** The script that puts the folder together refuses a BAM or SAM file, a table of records of run 012, and a table of molecules. It refuses a table with read names other than the three tables of examples of each part, any read name that is not one of the examples, and any stretch of twenty or more letters of `A`, `C`, `G`, `T`, and `N`. It checks that every table has the `selection`, the `stratum`, and the line of the draw.
10. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.

## 7. Steps A and B, part L: the twelve of the draw

Step A printed (`provenance/run-logs/A.molecules.txt`): **[ran]**

```
15 drawn introns, 19 sites, 2 drawn introns with a candidate, 1 with a context site
```

Step B printed (`provenance/run-logs/B.records.txt`): **[ran]**

```
759 transcript records and 155 genome records of 75 molecules
```

Neither step stopped. So the draw is the file of the checksum, every row of the genome stage has its record, every intron of the draw has rows, and the script's own counts at each of the 19 sites are those of run 012: the molecules that count, the direct ones, and the direct ones without an inserted base. In step B every record was the one that the examples name. **[ran]**


### What is known beforehand, part L

**The sites.** The specification gives 19 sites in all, 2 drawn introns with a candidate, and 1 with a context site. The run found 19, 2, and 1: this holds. **[ran]**

**The two with a candidate are the targeted ones:** the drawn introns with a candidate are those of line 480 (`CG2033`, `targeted`), line 533 (`CG3019`, `targeted`). This holds. **[ran]**

The two targeted introns and the other thirteen, statement by statement: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| `CG2033` has two candidates, with the same start as the drawn intron and their ends 4 and 8 bases on | candidates at the offsets (0, 4), (0, 8) | holds |
| Each has 166 molecules, all of them direct | 166 molecules and 166 direct; 166 and 166 | holds |
| At the one 4 bases on, all 166 are direct without an inserted base | 166 | holds |
| At the one 8 bases on, 1 is, and the other 165 are direct only by a record with read bases inserted between the two bases | 1 without an inserted base, of 166 direct | holds |
| The drawn intron has 166 molecules too | 166 | holds |
| One context site: an intron of the gene that ends before the drawn one begins, with 35 bases between the two | 1 context site, with 35 bases between its end and the drawn start | holds |
| `CG3019` has one candidate, 6 and 5 bases before at its two ends | candidate at the offsets (-6, -5) | holds |
| with 77 molecules, all direct, and all without an inserted base | 77 molecules, 77 direct, 77 without an inserted base | holds |
| The drawn intron has 142 | 142 | holds |
| None of the twelve drawn introns and not the joint one has another site | 13 of the 13 have no other site | holds |

**The molecules at each drawn intron,** as the run found them, with the number of the specification in brackets. The last two columns set `aligned_5_and_not_crossed_in_the_table` of the summary beside the direct and the shifted molecules together: **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` |  | `aligned_5_and_not_crossed_in_the_table` | Beside `direct` and `possible_shift` together |
|---:|---|---|---:|---:|---:|---:|---|---:|---|
| 732 | `CG33236` | cross | 15 (15) | 15 (15) | 1 (1) | 6 (6) | holds | 7 | the same |
| 184 | `CG12819` | cross | 155 (155) | 155 (155) | 0 (0) | 0 (0) | holds | 0 | the same |
| 1345 | `CG8799` | cross | 58 (58) | 58 (58) | 0 (0) | 0 (0) | holds | 0 | the same |
| 842 | `CG40196` | boundary | 376 (376) | 376 (376) | 0 (0) | 374 (374) | holds | 374 | the same |
| 848 | `CG4021` | boundary | 107 (107) | 107 (107) | 0 (0) | 107 (107) | holds | 107 | the same |
| 603 | `CG31668` | boundary | 148 (148) | 148 (148) | 1 (1) | 147 (147) | holds | 148 | the same |
| 648 | `CG32506` | flank | 190 (190) | 190 (190) | 0 (0) | 0 (0) | holds | 0 | the same |
| 693 | `CG32744` | flank | 184 (184) | 173 (173) | 0 (0) | 0 (0) | holds | 0 | the same |
| 159 | `CG12359` | flank | 179 (179) | 179 (179) | 0 (0) | 0 (0) | holds | 0 | the same |
| 661 | `CG32580` | underhalf | 616 (616) | 616 (616) | 265 (265) | 0 (0) | holds | 265 | the same |
| 335 | `CG1651` | underhalf | 492 (492) | 492 (492) | 224 (224) | 0 (0) | holds | 224 | the same |
| 148 | `CG12101` | underhalf | 335 (335) | 335 (335) | 139 (139) | 196 (196) | holds | 335 | the same |
| 669 | `CG32602` | joint | 162 (162) | 162 (162) | 4 (4) | 1 (1) | holds | 5 | the same |
| 480 | `CG2033` | boundary, targeted | 166 (166) | 166 (166) | 1 (1) | 164 (164) | holds | 165 | the same |
| 533 | `CG3019` | boundary, targeted | 142 (142) | 142 (142) | 0 (0) | 142 (142) | holds | 142 | the same |

**A molecule that does not count is `left_out`, and is apart from the support:** line 693 has 184 molecules, of which 173 count and 11 are left out. **[ran]**


### The twelve introns of the draw

Three from each of four strata. Three introns of a stratum of 22, 12, 8, or 13 give no rate. **[read]** (the specification)

### The stratum `cross`

#### Line 732: `CG33236`, `NC_004354.4`, 14,061,328 to 14,061,384 (`draw`, `cross`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 15 | 15 | 1 | 1 | 6 | 8 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 15 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 84 | 0 | 0 | 8 | 53.3% |
| `possible_shift` | before | . | 3 | 0 | 5+ | 6 | 40.0% |
| `direct` | none | . | 0 | 0 | 5+ | 1 | 6.7% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 84, 0 read bases inserted between the two bases, smaller flank 0. It has 8 of the 15 molecules (53.3%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 30 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 3 | 0 | 5+ | `unclear` | 10 |
| `crossed` | both | D | 84 | 0 | 0 | `not_aligned` | 8 |
| `crossed` | both | D | 84 | 0 | 0 | `unclear` | 7 |
| `possible_shift` | before | . | 3 | 0 | 5+ | `not_aligned` | 2 |
| `crossed` | both | D | 84 | 0 | 0 | `elsewhere` | 2 |
| `direct` | none | . | 0 | 0 | 5+ | `unclear` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 1 |
| `possible_shift` | `another_contig` | 4 |
| `possible_shift` | `conflicting` | 1 |
| `possible_shift` | `unplaced` | 1 |
| `crossed` | `another_contig` | 3 |
| `crossed` | `conflicting` | 3 |
| `crossed` | `unplaced` | 2 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 15 molecules, 7 have five aligned bases on each side on a row that counts, 1 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 1 `direct`, 2 `possible_shift`, 2 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.180085` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2857932 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | + | 324 to 934 | 287 to 805 | 27,247 | 286, 26442 | `26M34D` |
| `SRR10238607.180085` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2857933 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | + | 324 to 934 | 5,367 to 5,885 | 27,247 | 5366, 21362 | `26M34D` |
| `SRR10238607.304146` | `possible_shift` | drawn, 14,061,328 to 14,061,384 | 2858562 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `possible_shift` | - | 324 to 698 | 3,629 to 3,921 | 18,256 | 14335, 3628 | `27M3D6M7D7M1I2M5D3M` |
| `SRR10238607.432729` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2858590 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | - | 324 to 934 | 10,328 to 10,845 | 30,451 | 19606, 10327 | `26M34D` |
| `SRR10238607.432729` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2858591 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | - | 324 to 934 | 23,408 to 23,919 | 30,451 | 6532, 23407 | `26M34D` |
| `SRR10238607.432729` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2858592 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | - | 324 to 934 | 4,756 to 5,272 | 30,451 | 25179, 4755 | `26M34D` |
| `SRR10238607.606581` | `possible_shift` | drawn, 14,061,328 to 14,061,384 | 2858759 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `possible_shift` | - | 324 to 934 | 20,273 to 20,792 | 24,759 | 3967, 20272 | `27M3D6M7D7M1I2M5D3M` |
| `SRR10238607.606581` | `possible_shift` | drawn, 14,061,328 to 14,061,384 | 2858760 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `possible_shift` | - | 324 to 934 | 13,085 to 13,604 | 24,759 | 11155, 13084 | `27M3D6M7D7M1I2M5D3M` |
| `SRR10238607.884863` | `direct` | drawn, 14,061,328 to 14,061,384 | 2858912 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `direct` | - | 324 to 934 | 1,821 to 2,341 | 30,030 | 27689, 1820 | `27M2D7M7D7M1I2M5D3M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `27M2D7M7D7M1I2M5D3M` (1 row); `possible_shift`: `27M3D6M7D7M1I2M5D3M` (3 rows); `crossed`: `26M34D` (5 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.180085` | 0 | 82190 | `NC_024512.1` | 884,450 to 885,676 | - | 25,906 to 27,128 | 27,247 | 0 | secondary |
| `SRR10238607.180085` | 0 | 82198 | `NC_024512.1` | 889,765 to 895,558 | - | 19,337 to 24,251 | 27,247 | 60 | primary |
| `SRR10238607.180085` | 0 | 82199 | `NC_024512.1` | 889,765 to 894,229 | - | 8,368 to 12,740 | 27,247 | 60 | supplementary |
| `SRR10238607.180085` | 0 | 82205 | `NC_024512.1` | 895,123 to 895,558 | - | 7,818 to 8,252 | 27,247 | 60 | supplementary |
| `SRR10238607.180085` | 0 | 82207 | `NC_024512.1` | 896,855 to 897,837 | - | 5,255 to 6,234 | 27,247 | 60 | supplementary |
| `SRR10238607.180085` | 0 | 82211 | `NC_024512.1` | 909,340 to 910,560 | - | 394 to 1,592 | 27,247 | 26 | supplementary |
| `SRR10238607.180085` | 0 | 82212 | `NC_024512.1` | 912,597 to 913,449 | + | 5,339 to 6,047 | 27,247 | 0 | secondary |
| `SRR10238607.180085` | 0 | 82213 | `NC_024512.1` | 919,662 to 921,229 | + | 14,038 to 15,603 | 27,247 | 60 | supplementary |
| `SRR10238607.180085` | 0 | 82214 | `NC_024512.1` | 930,398 to 931,725 | + | 25,548 to 26,846 | 27,247 | 60 | supplementary |
| `SRR10238607.304146` | 0 | 4240 | `NC_004354.4` | 6,171,630 to 6,179,021 | - | 6,653 to 14,051 | 18,256 | 1 | primary |
| `SRR10238607.304146` | 0 | 6166 | `NC_004354.4` | 10,272,831 to 10,276,446 | + | 1 to 3,624 | 18,256 | 1 | supplementary |
| `SRR10238607.304146` | 0 | 33021 | `NT_033778.4` | 2,323,745 to 2,331,133 | - | 6,661 to 14,047 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 33044 | `NT_033778.4` | 2,330,480 to 2,337,872 | - | 6,653 to 14,043 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 58489 | `NT_037436.4` | 22,812,262 to 22,819,647 | + | 6,653 to 14,052 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 59060 | `NT_037436.4` | 23,157,188 to 23,164,591 | - | 6,653 to 14,052 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 59091 | `NT_037436.4` | 23,165,956 to 23,173,359 | - | 6,653 to 14,052 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 82407 | `NC_024512.1` | 2,503,957 to 2,506,804 | - | 3,797 to 6,643 | 18,256 | 30 | supplementary |
| `SRR10238607.304146` | 0 | 82411 | `NC_024512.1` | 2,513,815 to 2,517,990 | - | 14,060 to 17,811 | 18,256 | 1 | supplementary |
| `SRR10238607.304146` | 0 | 82603 | `NW_001845812.1` | 375 to 820 | + | 17,812 to 18,256 | 18,256 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 20031 | `NT_033779.5` | 3,202,794 to 3,210,165 | - | 13,745 to 21,139 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 46024 | `NT_033778.4` | 24,727,939 to 24,735,389 | + | 13,745 to 21,139 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 56538 | `NT_037436.4` | 19,117,098 to 19,124,487 | - | 13,745 to 21,139 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 62765 | `NT_033777.3` | 3,432,771 to 3,440,260 | + | 13,745 to 21,139 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 76817 | `NT_033777.3` | 28,173,725 to 28,181,098 | + | 13,745 to 21,140 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 82193 | `NC_024512.1` | 889,765 to 894,229 | + | 6,686 to 10,873 | 30,451 | 36 | supplementary |
| `SRR10238607.432729` | 0 | 82194 | `NC_024512.1` | 889,765 to 893,945 | + | 25,284 to 29,383 | 30,451 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 82202 | `NC_024512.1` | 891,223 to 894,229 | + | 21,140 to 23,947 | 30,451 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 82216 | `NC_024512.1` | 1,050,550 to 1,051,930 | + | 12,365 to 13,744 | 30,451 | 21 | supplementary |
| `SRR10238607.432729` | 0 | 82323 | `NC_024512.1` | 1,919,365 to 1,926,759 | - | 13,745 to 21,139 | 30,451 | 1 | primary |
| `SRR10238607.432729` | 0 | 82444 | `NC_024512.1` | 2,639,562 to 2,640,710 | - | 10,984 to 12,128 | 30,451 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 82449 | `NC_024512.1` | 2,652,423 to 2,656,504 | - | 5,409 to 9,410 | 30,451 | 50 | supplementary |
| `SRR10238607.432729` | 0 | 82456 | `NC_024512.1` | 2,659,664 to 2,661,951 | - | 369 to 5,167 | 30,451 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 82461 | `NC_024512.1` | 2,661,209 to 2,661,951 | - | 29,631 to 30,345 | 30,451 | 21 | supplementary |
| `SRR10238607.432729` | 0 | 82608 | `NW_001846591.1` | 1 to 1,176 | - | 11,537 to 12,763 | 30,451 | 13 | supplementary |
| `SRR10238607.432729` | 0 | 82618 | `NW_001847252.1` | 1 to 310 | - | 125 to 434 | 30,451 | 60 | supplementary |
| `SRR10238607.606581` | 0 | 28529 | `NT_033779.5` | 20,159,017 to 20,164,268 | + | 4,150 to 8,562 | 24,759 | 3 | supplementary |
| `SRR10238607.606581` | 0 | 46031 | `NT_033778.4` | 24,727,939 to 24,731,888 | - | 1 to 3,947 | 24,759 | 1 | supplementary |
| `SRR10238607.606581` | 0 | 82408 | `NC_024512.1` | 2,508,943 to 2,509,145 | - | 3,948 to 4,150 | 24,759 | 1 | supplementary |
| `SRR10238607.606581` | 0 | 82416 | `NC_024512.1` | 2,530,957 to 2,543,088 | - | 8,597 to 24,759 | 24,759 | 60 | primary |
| `SRR10238607.884863` | 0 | 82414 | `NC_024512.1` | 2,522,421 to 2,528,451 | - | 23,695 to 29,487 | 30,030 | 0 | secondary |
| `SRR10238607.884863` | 0 | 82415 | `NC_024512.1` | 2,528,821 to 2,543,272 | - | 42 to 22,720 | 30,030 | 59 | primary |
| `SRR10238607.884863` | 0 | 82420 | `NC_024512.1` | 2,542,193 to 2,543,523 | - | 22,361 to 24,263 | 30,030 | 2 | supplementary |
| `SRR10238607.884863` | 0 | 82423 | `NC_024512.1` | 2,564,993 to 2,579,332 | - | 42 to 22,720 | 30,030 | 0 | secondary |
| `SRR10238607.884863` | 0 | 82425 | `NC_024512.1` | 2,567,203 to 2,573,140 | - | 23,708 to 29,487 | 30,030 | 27 | supplementary |
| `SRR10238607.884863` | 0 | 82426 | `NC_024512.1` | 2,567,832 to 2,582,172 | - | 42 to 22,720 | 30,030 | 0 | secondary |
| `SRR10238607.884863` | 0 | 82429 | `NC_024512.1` | 2,572,881 to 2,578,765 | - | 23,760 to 29,487 | 30,030 | 0 | secondary |
| `SRR10238607.884863` | 0 | 82430 | `NC_024512.1` | 2,573,522 to 2,587,881 | - | 42 to 22,720 | 30,030 | 0 | secondary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.606581` (`possible_shift`): 4 records on `NC_024512.1` - and `NT_033778.4` - and `NT_033779.5` +, read bases 4,150 to 8,562, 1 to 3,947, 3,948 to 4,150, 8,597 to 24,759. **[ran]**
- `SRR10238607.180085` (`crossed`): 9 records on `NC_024512.1` + and `NC_024512.1` -, read bases 25,906 to 27,128, 19,337 to 24,251, 8,368 to 12,740, 7,818 to 8,252, 5,255 to 6,234, 394 to 1,592, 5,339 to 6,047, 14,038 to 15,603, 25,548 to 26,846. **[ran]**
- `SRR10238607.884863` (`direct`): 8 records on `NC_024512.1` -, read bases 23,695 to 29,487, 42 to 22,720, 22,361 to 24,263, 42 to 22,720, 23,708 to 29,487, 42 to 22,720, 23,760 to 29,487, 42 to 22,720. **[ran]**
- `SRR10238607.432729` (`crossed`): 16 records on `NC_024512.1` + and `NC_024512.1` - and `NT_033777.3` + and `NT_033778.4` + and `NT_033779.5` - and `NT_037436.4` - and `NW_001846591.1` - and `NW_001847252.1` -, read bases 13,745 to 21,139, 13,745 to 21,139, 13,745 to 21,139, 13,745 to 21,139, 13,745 to 21,140, 6,686 to 10,873, 25,284 to 29,383, 21,140 to 23,947, 12,365 to 13,744, 13,745 to 21,139, 10,984 to 12,128, 5,409 to 9,410, 369 to 5,167, 29,631 to 30,345, 11,537 to 12,763, 125 to 434. **[ran]**
- `SRR10238607.304146` (`possible_shift`): 10 records on `NC_004354.4` + and `NC_004354.4` - and `NC_024512.1` - and `NT_033778.4` - and `NT_037436.4` + and `NT_037436.4` - and `NW_001845812.1` +, read bases 6,653 to 14,051, 1 to 3,624, 6,661 to 14,047, 6,653 to 14,043, 6,653 to 14,052, 6,653 to 14,052, 6,653 to 14,052, 3,797 to 6,643, 14,060 to 17,811, 17,812 to 18,256. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 1 direct example have `27M2D7M7D7M1I2M5D3M`, and those of the 4 others have `26M34D`, `27M3D6M7D7M1I2M5D3M` (none in both); the number of genome records by mate: not the same in the two groups; the contigs of the genome records: not the same in the two groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

#### Line 184: `CG12819`, `NT_033777.3`, 10,337,160 to 10,337,221 (`draw`, `cross`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 155 | 155 | 0 | 0 | 0 | 155 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 155 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 313 | 0 | 0 | 155 | 100.0% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 313, 0 read bases inserted between the two bases, smaller flank 0. It has 155 of the 155 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 316 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 313 | 0 | 0 | `elsewhere` | 316 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `gene_contig` | 155 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 155 molecules, 0 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.829924` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14076857 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | + | 2,385 to 4,775 | 337 to 2,468 | 32,326 | 336, 29858 | `60D` |
| `SRR10238607.593890` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14076989 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | + | 2,748 to 4,439 | 13,400 to 14,840 | 19,855 | 13399, 5015 | `60D` |
| `SRR10238607.923735` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077103 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | - | 3,172 to 4,775 | 25,460 to 26,813 | 26,813 | 0, 25459 | `60D` |
| `SRR10238607.278131` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077106 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | + | 3,191 to 4,775 | 16,286 to 17,617 | 20,604 | 16285, 2987 | `60D` |
| `SRR10238607.758948` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077109 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | + | 3,196 to 4,513 | 13,422 to 14,488 | 23,106 | 13421, 8618 | `60D` |
| `SRR10238607.829924` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077577 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | + | 2,286 to 4,676 | 337 to 2,468 | 32,326 | 336, 29858 | `60D` |
| `SRR10238607.593890` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077709 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | + | 2,649 to 4,340 | 13,400 to 14,840 | 19,855 | 13399, 5015 | `60D` |
| `SRR10238607.923735` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077823 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | - | 3,073 to 4,676 | 25,460 to 26,813 | 26,813 | 0, 25459 | `60D` |
| `SRR10238607.278131` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077826 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | + | 3,092 to 4,676 | 16,286 to 17,617 | 20,604 | 16285, 2987 | `60D` |
| `SRR10238607.758948` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077829 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | + | 3,097 to 4,414 | 13,422 to 14,488 | 23,106 | 13421, 8618 | `60D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `60D` (10 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.278131` | 0 | 66372 | `NT_033777.3` | 10,323,272 to 10,350,779 | + | 1 to 20,603 | 20,604 | 60 | primary |
| `SRR10238607.593890` | 0 | 66387 | `NT_033777.3` | 10,325,669 to 10,345,565 | + | 1 to 19,855 | 19,855 | 60 | primary |
| `SRR10238607.758948` | 0 | 66393 | `NT_033777.3` | 10,326,095 to 10,349,262 | + | 1 to 23,106 | 23,106 | 60 | primary |
| `SRR10238607.829924` | 0 | 66469 | `NT_033777.3` | 10,338,395 to 10,370,824 | + | 1 to 32,326 | 32,326 | 60 | primary |
| `SRR10238607.923735` | 0 | 66480 | `NT_033777.3` | 10,339,519 to 10,366,335 | - | 1 to 26,813 | 26,813 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.278131` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 20,603. **[ran]**
- `SRR10238607.593890` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 19,855. **[ran]**
- `SRR10238607.923735` (`crossed`): 1 record on `NT_033777.3` -, read bases 1 to 26,813. **[ran]**
- `SRR10238607.829924` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 32,326. **[ran]**
- `SRR10238607.758948` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 23,106. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 1345: `CG8799`, `NT_033778.4`, 9,391,421 to 9,391,476 (`draw`, `cross`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 58 | 58 | 0 | 0 | 0 | 58 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 58 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 471 | 0 | 0 | 58 | 100.0% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 471, 0 read bases inserted between the two bases, smaller flank 0. It has 58 of the 58 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 115 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 471 | 0 | 0 | `not_aligned` | 109 |
| `crossed` | both | D | 471 | 0 | 0 | `unclear` | 6 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `unplaced` | 55 |
| `crossed` | `gene_contig` | 3 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 58 molecules, 0 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.779961` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836416 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | + | 540 to 1,779 | 20,840 to 21,728 | 25,091 | 20839, 3363 | `60D` |
| `SRR10238607.257030` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836440 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | - | 540 to 2,744 | 14,056 to 15,909 | 25,066 | 9157, 14055 | `60D` |
| `SRR10238607.623805` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836456 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | - | 540 to 1,800 | 14,635 to 15,544 | 24,544 | 9000, 14634 | `60D` |
| `SRR10238607.277348` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836487 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | + | 687 to 2,744 | 8,149 to 9,735 | 25,493 | 8148, 15758 | `60D` |
| `SRR10238607.512709` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836511 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | - | 687 to 1,910 | 14,105 to 14,858 | 24,409 | 9551, 14104 | `60D` |
| `SRR10238607.277348` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837222 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | + | 452 to 2,656 | 7,881 to 9,735 | 25,493 | 7880, 15758 | `60D` |
| `SRR10238607.779961` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837234 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | + | 452 to 1,691 | 20,840 to 21,728 | 25,091 | 20839, 3363 | `60D` |
| `SRR10238607.257030` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837258 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | - | 452 to 2,656 | 14,056 to 15,909 | 25,066 | 9157, 14055 | `60D` |
| `SRR10238607.512709` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837268 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | - | 452 to 1,822 | 14,105 to 15,126 | 24,409 | 9283, 14104 | `60D` |
| `SRR10238607.623805` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837274 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | - | 452 to 1,712 | 14,635 to 15,544 | 24,544 | 9000, 14634 | `60D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `60D` (10 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.257030` | 0 | 37743 | `NT_033778.4` | 9,385,814 to 9,407,351 | - | 1 to 25,066 | 25,066 | 60 | primary |
| `SRR10238607.277348` | 0 | 37748 | `NT_033778.4` | 9,387,090 to 9,409,055 | + | 1 to 25,493 | 25,493 | 60 | primary |
| `SRR10238607.512709` | 0 | 37742 | `NT_033778.4` | 9,385,679 to 9,406,570 | - | 1 to 24,409 | 24,409 | 60 | primary |
| `SRR10238607.623805` | 0 | 37746 | `NT_033778.4` | 9,385,959 to 9,412,616 | - | 1 to 24,544 | 24,544 | 60 | primary |
| `SRR10238607.779961` | 0 | 37716 | `NT_033778.4` | 9,374,105 to 9,395,697 | + | 1 to 25,091 | 25,091 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.623805` (`crossed`): 1 record on `NT_033778.4` -, read bases 1 to 24,544. **[ran]**
- `SRR10238607.277348` (`crossed`): 1 record on `NT_033778.4` +, read bases 1 to 25,493. **[ran]**
- `SRR10238607.512709` (`crossed`): 1 record on `NT_033778.4` -, read bases 1 to 24,409. **[ran]**
- `SRR10238607.779961` (`crossed`): 1 record on `NT_033778.4` +, read bases 1 to 25,091. **[ran]**
- `SRR10238607.257030` (`crossed`): 1 record on `NT_033778.4` -, read bases 1 to 25,066. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

### The stratum `boundary`

#### Line 842: `CG40196`, `NT_033778.4`, 1,516,662 to 1,521,331 (`draw`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 376 | 376 | 0 | 0 | 374 | 2 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 376 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 5 | 0 | 5+ | 373 | 99.2% |
| `possible_shift` | before | . | 3 | 0 | 5+ | 1 | 0.3% |
| `crossed` | both | D | 4 | 0 | 5+ | 1 | 0.3% |
| `crossed` | both | D | 6 | 0 | 5+ | 1 | 0.3% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 5, 0 read bases inserted between the two bases, smaller flank 5+. It has 373 of the 376 molecules (99.2%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 2,592 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 5 | 0 | 5+ | `parent_without_intron` | 2,264 |
| `possible_shift` | before | . | 5 | 0 | 5+ | `not_aligned` | 292 |
| `crossed` | both | D | 6 | 0 | 5+ | `parent_without_intron` | 12 |
| `crossed` | both | D | 3 | 0 | 5+ | `parent_without_intron` | 8 |
| `possible_shift` | before | . | 3 | 0 | 5+ | `parent_without_intron` | 4 |
| `possible_shift` | before | . | 5 | 0 | 5+ | `unclear` | 4 |
| `crossed` | both | D | 4 | 0 | 5+ | `parent_without_intron` | 4 |
| `crossed` | both | D | 6 | 0 | 5+ | `not_aligned` | 4 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `gene_contig` | 328 |
| `possible_shift` | `unplaced` | 38 |
| `possible_shift` | `conflicting` | 8 |
| `crossed` | `gene_contig` | 2 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 376 molecules, 376 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 4 `possible_shift`, 1 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.275448` | `crossed` | drawn, 1,516,662 to 1,521,331 | 7848767 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `crossed` | + | 186 to 1,606 | 24,815 to 26,395 | 29,001 | 24814, 2606 | `28M4D28M` |
| `SRR10238607.516647` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7848827 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | + | 186 to 2,613 | 17,883 to 27,639 | 27,639 | 17882, 0 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7848919 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | + | 186 to 4,125 | 4,007 to 8,105 | 23,659 | 4006, 15554 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7848920 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | + | 186 to 4,125 | 11,913 to 15,812 | 23,659 | 11912, 7847 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849135 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 4,125 | 17,754 to 21,857 | 25,833 | 3976, 17753 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849136 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 4,125 | 10,053 to 13,951 | 25,833 | 11882, 10052 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849325 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 4,125 | 13,424 to 17,531 | 21,369 | 3838, 13423 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849326 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 4,125 | 5,423 to 9,518 | 21,369 | 11851, 5422 | `25M5D20M1D9M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849327 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 1,652 | 1 to 1,622 | 21,369 | 19747, 0 | `25M5D30M` |
| `SRR10238607.275448` | `crossed` | drawn, 1,516,662 to 1,521,331 | 7854829 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `crossed` | + | 1 to 1,358 | 24,616 to 26,133 | 29,001 | 24615, 2868 | `28M4D28M` |
| `SRR10238607.516647` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7854888 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | + | 1 to 1,358 | 17,684 to 19,193 | 27,639 | 17683, 8446 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7854979 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | + | 1 to 1,358 | 3,810 to 5,316 | 23,659 | 3809, 18343 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7854980 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | + | 1 to 1,358 | 11,715 to 13,226 | 23,659 | 11714, 10433 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855193 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 12,639 to 14,149 | 25,833 | 11684, 12638 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855194 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 20,545 to 22,055 | 25,833 | 3778, 20544 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855380 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 310 to 1,821 | 21,369 | 19548, 309 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855381 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 16,218 to 17,728 | 21,369 | 3641, 16217 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855382 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 8,211 to 9,716 | 21,369 | 11653, 8210 | `25M5D20M1D9M` |
| `SRR10238607.275448` | `crossed` | drawn, 1,516,662 to 1,521,331 | 7861480 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `crossed` | + | 78 to 1,102 | 24,881 to 26,060 | 29,001 | 24880, 2941 | `28M4D28M` |
| `SRR10238607.516647` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861534 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | + | 78 to 1,102 | 17,949 to 19,120 | 27,639 | 17948, 8519 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861613 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | + | 78 to 1,102 | 4,073 to 5,243 | 23,659 | 4072, 18416 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861614 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | + | 78 to 1,102 | 11,978 to 13,153 | 23,659 | 11977, 10506 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861812 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 12,712 to 13,885 | 25,833 | 11948, 12711 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861813 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 20,618 to 21,791 | 25,833 | 4042, 20617 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861985 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 16,292 to 17,465 | 21,369 | 3904, 16291 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861986 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 383 to 1,556 | 21,369 | 19813, 382 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861987 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 8,284 to 9,452 | 21,369 | 11917, 8283 | `25M5D20M1D9M` |
| `SRR10238607.275448` | `crossed` | drawn, 1,516,662 to 1,521,331 | 7862561 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `crossed` | + | 91 to 1,155 | 24,837 to 26,060 | 29,001 | 24836, 2941 | `28M4D28M` |
| `SRR10238607.516647` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862620 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | + | 91 to 1,155 | 17,905 to 19,120 | 27,639 | 17904, 8519 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862710 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | + | 91 to 1,155 | 4,029 to 5,243 | 23,659 | 4028, 18416 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862711 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | + | 91 to 1,155 | 11,935 to 13,153 | 23,659 | 11934, 10506 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862926 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 12,712 to 13,929 | 25,833 | 11904, 12711 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862927 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 20,618 to 21,835 | 25,833 | 3998, 20617 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7863119 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 16,292 to 17,509 | 21,369 | 3860, 16291 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7863120 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 383 to 1,600 | 21,369 | 19769, 382 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7863121 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 8,284 to 9,496 | 21,369 | 11873, 8283 | `25M5D20M1D9M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `25M5D30M` (28 rows), `25M5D20M1D9M` (4 rows); `crossed`: `28M4D28M` (4 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.275448` | 0 | 3088 | `NC_004354.4` | 4,828,023 to 4,830,601 | + | 26,396 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.275448` | 0 | 14755 | `NC_004354.4` | 21,680,557 to 21,683,140 | + | 26,395 to 28,994 | 29,001 | 4 | supplementary |
| `SRR10238607.275448` | 0 | 32250 | `NT_033778.4` | 1,515,329 to 1,546,188 | - | 1 to 26,395 | 29,001 | 60 | primary |
| `SRR10238607.275448` | 0 | 32663 | `NT_033778.4` | 1,717,709 to 1,720,283 | + | 26,396 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.275448` | 0 | 34229 | `NT_033778.4` | 4,174,751 to 4,177,331 | + | 26,396 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.275448` | 0 | 76418 | `NT_033777.3` | 26,563,083 to 26,565,633 | - | 26,423 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.275448` | 0 | 76918 | `NT_033777.3` | 28,763,943 to 28,766,521 | + | 26,396 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.300309` | 0 | 31644 | `NT_033778.4` | 1,511,741 to 1,516,662 | + | 16,704 to 21,612 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 31645 | `NT_033778.4` | 1,511,741 to 1,516,662 | + | 9,002 to 13,706 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 32223 | `NT_033778.4` | 1,515,310 to 1,525,417 | + | 1 to 10,090 | 25,833 | 60 | primary |
| `SRR10238607.300309` | 0 | 32356 | `NT_033778.4` | 1,521,333 to 1,522,773 | + | 13,702 to 15,132 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 32357 | `NT_033778.4` | 1,521,333 to 1,522,773 | + | 21,608 to 23,035 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 32509 | `NT_033778.4` | 1,522,028 to 1,525,417 | + | 14,397 to 17,791 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 32510 | `NT_033778.4` | 1,522,028 to 1,525,417 | + | 22,303 to 25,783 | 25,833 | 60 | supplementary |
| `SRR10238607.516647` | 0 | 31430 | `NT_033778.4` | 1,492,651 to 1,539,444 | - | 1 to 25,328 | 27,639 | 60 | primary |
| `SRR10238607.516647` | 0 | 32169 | `NT_033778.4` | 1,514,322 to 1,515,332 | - | 26,633 to 27,639 | 27,639 | 60 | supplementary |
| `SRR10238607.795434` | 0 | 31977 | `NT_033778.4` | 1,511,741 to 1,525,417 | - | 79 to 9,155 | 23,659 | 60 | primary |
| `SRR10238607.795434` | 0 | 31978 | `NT_033778.4` | 1,511,741 to 1,525,417 | - | 8,068 to 16,861 | 23,659 | 60 | supplementary |
| `SRR10238607.795434` | 0 | 32321 | `NT_033778.4` | 1,517,502 to 1,525,417 | - | 15,775 to 23,659 | 23,659 | 60 | supplementary |
| `SRR10238607.853118` | 0 | 31764 | `NT_033778.4` | 1,511,741 to 1,525,442 | + | 12,367 to 21,369 | 21,369 | 60 | primary |
| `SRR10238607.853118` | 0 | 31765 | `NT_033778.4` | 1,511,741 to 1,525,417 | + | 4,373 to 13,461 | 21,369 | 60 | supplementary |
| `SRR10238607.853118` | 0 | 32220 | `NT_033778.4` | 1,515,283 to 1,525,417 | + | 1 to 5,461 | 21,369 | 60 | supplementary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.516647` (`possible_shift`): 2 records on `NT_033778.4` -, read bases 1 to 25,328, 26,633 to 27,639. **[ran]**
- `SRR10238607.275448` (`crossed`): 7 records on `NC_004354.4` + and `NT_033777.3` + and `NT_033777.3` - and `NT_033778.4` + and `NT_033778.4` -, read bases 26,396 to 28,994, 26,395 to 28,994, 1 to 26,395, 26,396 to 28,994, 26,396 to 28,994, 26,423 to 28,994, 26,396 to 28,994. **[ran]**
- `SRR10238607.853118` (`possible_shift`): 3 records on `NT_033778.4` +, read bases 12,367 to 21,369, 4,373 to 13,461, 1 to 5,461. **[ran]**
- `SRR10238607.795434` (`possible_shift`): 3 records on `NT_033778.4` -, read bases 79 to 9,155, 8,068 to 16,861, 15,775 to 23,659. **[ran]**
- `SRR10238607.300309` (`possible_shift`): 7 records on `NT_033778.4` +, read bases 16,704 to 21,612, 9,002 to 13,706, 1 to 10,090, 13,702 to 15,132, 21,608 to 23,035, 14,397 to 17,791, 22,303 to 25,783. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 848: `CG4021`, `NT_033778.4`, 21,774,519 to 21,774,589 (`draw`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 107 | 107 | 0 | 0 | 107 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 107 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 3 | 0 | 5+ | 107 | 100.0% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 3, 0 read bases inserted between the two bases, smaller flank 5+. It has 107 of the 107 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 107 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 3 | 0 | 5+ | `elsewhere` | 107 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `another_contig` | 107 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 107 molecules, 107 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.720` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183283 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | + | 393 to 1,125 | 7,852 to 8,602 | 18,070 | 7851, 9468 | `6M3I2M1I19M3D5M7D4M1D7M6D` |
| `SRR10238607.319699` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183320 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | + | 393 to 1,125 | 3,341 to 4,090 | 24,370 | 3340, 20280 | `6M3I2M1I19M3D5M7D4M1D7M6D` |
| `SRR10238607.609752` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183351 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | + | 393 to 1,125 | 23,493 to 24,246 | 29,037 | 23492, 4791 | `6M3I2M1I19M3D5M7D4M1D7M6D` |
| `SRR10238607.103192` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183397 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | - | 393 to 1,125 | 7,019 to 7,771 | 24,163 | 16392, 7018 | `6M3I2M1I4M1I15M3D5M7D4M1D7M6D` |
| `SRR10238607.481773` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183440 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | - | 393 to 1,125 | 6,960 to 7,710 | 24,315 | 16605, 6959 | `6M3I2M1I19M3D5M7D4M1D7M6D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `6M3I2M1I19M3D5M7D4M1D7M6D` (4 rows), `6M3I2M1I4M1I15M3D5M7D4M1D7M6D` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.103192` | 0 | 29186 | `NT_033779.5` | 20,855,781 to 20,880,178 | + | 1 to 24,163 | 24,163 | 60 | primary |
| `SRR10238607.319699` | 0 | 29068 | `NT_033779.5` | 20,842,491 to 20,867,133 | - | 1 to 24,367 | 24,370 | 60 | primary |
| `SRR10238607.481773` | 0 | 29188 | `NT_033779.5` | 20,855,860 to 20,880,388 | + | 12 to 24,315 | 24,315 | 60 | primary |
| `SRR10238607.609752` | 0 | 29204 | `NT_033779.5` | 20,858,030 to 20,887,158 | - | 3 to 29,037 | 29,037 | 60 | primary |
| `SRR10238607.720` | 0 | 29166 | `NT_033779.5` | 20,853,320 to 20,871,662 | - | 1 to 18,070 | 18,070 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.103192` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 1 to 24,163. **[ran]**
- `SRR10238607.720` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 18,070. **[ran]**
- `SRR10238607.319699` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 24,367. **[ran]**
- `SRR10238607.481773` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 12 to 24,315. **[ran]**
- `SRR10238607.609752` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 3 to 29,037. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 603: `CG31668`, `NT_033779.5`, 2,205,868 to 2,205,933 (`draw`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 148 | 148 | 1 | 1 | 147 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 148 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | 145 | 98.0% |
| `possible_shift` | after | . | 2 | 0 | 5+ | 2 | 1.4% |
| `direct` | none | . | 0 | 0 | 5+ | 1 | 0.7% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+. It has 145 of the 148 molecules (98.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 148 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | `elsewhere` | 145 |
| `possible_shift` | after | . | 2 | 0 | 5+ | `elsewhere` | 2 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `gene_contig` | 1 |
| `possible_shift` | `gene_contig` | 147 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 148 molecules, 148 have five aligned bases on each side on a row that counts, 1 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 1 `direct`, 4 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.440194` | `possible_shift` | drawn, 2,205,868 to 2,205,933 | 5273685 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `possible_shift` | + | 24 to 1,837 | 4,090 to 6,313 | 27,172 | 4089, 20859 | `29M1D9M1D9M4I8M1I3M` |
| `SRR10238607.525120` | `possible_shift` | drawn, 2,205,868 to 2,205,933 | 5273773 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `possible_shift` | - | 24 to 1,837 | 17,467 to 19,690 | 27,586 | 7896, 17466 | `29M1D9M1D9M4I8M1I3M` |
| `SRR10238607.555045` | `possible_shift` | drawn, 2,205,868 to 2,205,933 | 5273777 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `possible_shift` | - | 24 to 1,837 | 2,944 to 5,196 | 30,502 | 25306, 2943 | `29M1D9M1D9M4I8M1D2M` |
| `SRR10238607.674172` | `direct` | drawn, 2,205,868 to 2,205,933 | 5273785 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `direct` | - | 24 to 1,837 | 3,699 to 5,920 | 25,291 | 19371, 3698 | `19M3I7M1I9M4I5M2I3M2D11M2D2M` |
| `SRR10238607.485899` | `possible_shift` | drawn, 2,205,868 to 2,205,933 | 5273810 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `possible_shift` | - | 174 to 1,837 | 23,489 to 25,562 | 25,562 | 0, 23488 | `29M1D9M1D9M4I8M1I3M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `19M3I7M1I9M4I5M2I3M2D11M2D2M` (1 row); `possible_shift`: `29M1D9M1D9M4I8M1I3M` (3 rows), `29M1D9M1D9M4I8M1D2M` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.440194` | 0 | 19520 | `NT_033779.5` | 2,185,889 to 2,213,109 | - | 1 to 27,172 | 27,172 | 60 | primary |
| `SRR10238607.485899` | 0 | 19505 | `NT_033779.5` | 2,183,309 to 2,208,871 | + | 1 to 25,562 | 25,562 | 60 | primary |
| `SRR10238607.525120` | 0 | 19537 | `NT_033779.5` | 2,189,299 to 2,216,920 | + | 1 to 27,586 | 27,586 | 60 | primary |
| `SRR10238607.555045` | 0 | 19636 | `NT_033779.5` | 2,203,894 to 2,234,184 | + | 1 to 30,502 | 30,502 | 60 | primary |
| `SRR10238607.674172` | 0 | 19626 | `NT_033779.5` | 2,203,107 to 2,228,409 | + | 1 to 25,291 | 25,291 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.525120` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 1 to 27,586. **[ran]**
- `SRR10238607.674172` (`direct`): 1 record on `NT_033779.5` +, read bases 1 to 25,291. **[ran]**
- `SRR10238607.440194` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 27,172. **[ran]**
- `SRR10238607.555045` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 1 to 30,502. **[ran]**
- `SRR10238607.485899` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 1 to 25,562. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 1 direct example have `19M3I7M1I9M4I5M2I3M2D11M2D2M`, and those of the 4 others have `29M1D9M1D9M4I8M1D2M`, `29M1D9M1D9M4I8M1I3M` (none in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

### The stratum `flank`

#### Line 648: `CG32506`, `NC_004354.4`, 20,461,597 to 20,461,650 (`draw`, `flank`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 190 | 190 | 0 | 0 | 0 | 0 | 190 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 190 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `other` | none | . | 0 | 0 | 4 | 189 | 99.5% |
| `other` | before | . | 3 | 0 | 4 | 1 | 0.5% |

The pattern with the most molecules: class `other`: neither base lacks a read base, not crossed, gap 0, 0 read bases inserted between the two bases, smaller flank 4. It has 189 of the 190 molecules (99.5%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `other` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 380 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `other` | none | . | 0 | 0 | 4 | `elsewhere` | 378 |
| `other` | before | . | 3 | 0 | 4 | `elsewhere` | 2 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `other` | `gene_contig` | 190 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 190 molecules, 0 have five aligned bases on each side on a row that counts, 189 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.69035` | `other` | drawn, 20,461,597 to 20,461,650 | 4758590 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | + | 643 to 3,993 | 2,035 to 5,863 | 21,144 | 2034, 15281 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.396860` | `other` | drawn, 20,461,597 to 20,461,650 | 4758620 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | + | 643 to 3,993 | 440 to 4,276 | 26,615 | 439, 22339 | `5D4M2D2M1I3M1I4M3D2M3D23M1D8M` |
| `SRR10238607.645264` | `other` | drawn, 20,461,597 to 20,461,650 | 4758649 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | + | 643 to 3,993 | 16,680 to 20,498 | 27,273 | 16679, 6775 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.660163` | `other` | drawn, 20,461,597 to 20,461,650 | 4758738 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | - | 643 to 3,993 | 14,634 to 18,456 | 27,093 | 8637, 14633 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.836924` | `other` | drawn, 20,461,597 to 20,461,650 | 4758756 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | - | 643 to 3,993 | 18,580 to 22,401 | 25,181 | 2780, 18579 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.69035` | `other` | drawn, 20,461,597 to 20,461,650 | 4759363 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | + | 643 to 3,993 | 2,035 to 5,863 | 21,144 | 2034, 15281 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.396860` | `other` | drawn, 20,461,597 to 20,461,650 | 4759393 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | + | 643 to 3,993 | 440 to 4,276 | 26,615 | 439, 22339 | `5D4M2D2M1I3M1I4M3D2M3D23M1D8M` |
| `SRR10238607.645264` | `other` | drawn, 20,461,597 to 20,461,650 | 4759422 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | + | 643 to 3,993 | 16,680 to 20,498 | 27,273 | 16679, 6775 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.660163` | `other` | drawn, 20,461,597 to 20,461,650 | 4759511 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | - | 643 to 3,993 | 14,634 to 18,456 | 27,093 | 8637, 14633 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.836924` | `other` | drawn, 20,461,597 to 20,461,650 | 4759529 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | - | 643 to 3,993 | 18,580 to 22,401 | 25,181 | 2780, 18579 | `5D4M2D2M1I3M1I4M3D2M3D32M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `other`: `5D4M2D2M1I3M1I4M3D2M3D32M` (8 rows), `5D4M2D2M1I3M1I4M3D2M3D23M1D8M` (2 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.396860` | 0 | 13947 | `NC_004354.4` | 20,438,909 to 20,465,466 | + | 1 to 26,615 | 26,615 | 60 | primary |
| `SRR10238607.645264` | 0 | 13812 | `NC_004354.4` | 20,422,638 to 20,449,974 | + | 1 to 27,273 | 27,273 | 60 | primary |
| `SRR10238607.660163` | 0 | 13875 | `NC_004354.4` | 20,430,701 to 20,457,821 | - | 1 to 27,093 | 27,093 | 60 | primary |
| `SRR10238607.69035` | 0 | 13933 | `NC_004354.4` | 20,437,314 to 20,458,459 | + | 1 to 21,142 | 21,144 | 60 | primary |
| `SRR10238607.836924` | 0 | 13927 | `NC_004354.4` | 20,436,053 to 20,461,634 | - | 50 to 25,181 | 25,181 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.396860` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 26,615. **[ran]**
- `SRR10238607.645264` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 27,273. **[ran]**
- `SRR10238607.660163` (`other`): 1 record on `NC_004354.4` -, read bases 1 to 27,093. **[ran]**
- `SRR10238607.836924` (`other`): 1 record on `NC_004354.4` -, read bases 50 to 25,181. **[ran]**
- `SRR10238607.69035` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 21,142. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 693: `CG32744`, `NC_004354.4`, 6,278,754 to 6,279,135 (`draw`, `flank`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 184 | 173 | 0 | 0 | 0 | 4 | 169 | 11 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 184 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `other` | none | . | 0 | 0 | 3 | 168 | 91.3% |
| `left_out` | none | . | 0 | 0 | 5+ | 11 | 6.0% |
| `crossed` | both | D | 3 | 0 | 5+ | 4 | 2.2% |
| `other` | after | . | 6 | 0 | 2 | 1 | 0.5% |

The pattern with the most molecules: class `other`: neither base lacks a read base, not crossed, gap 0, 0 read bases inserted between the two bases, smaller flank 3. It has 168 of the 184 molecules (91.3%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `other` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 485 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `other` | none | . | 0 | 0 | 3 | `elsewhere` | 330 |
| `left_out` | none | . | 0 | 0 | 5+ | `parent_with_intron` | 146 |
| `crossed` | both | D | 3 | 0 | 5+ | `elsewhere` | 8 |
| `other` | after | . | 6 | 0 | 2 | `elsewhere` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `gene_contig` | 4 |
| `other` | `gene_contig` | 169 |
| `left_out` | `gene_contig` | 11 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 184 molecules, 4 have five aligned bases on each side on a row that counts, 168 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 2 `crossed`, 3 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.873040` | `other` | drawn, 6,278,754 to 6,279,135 | 1036295 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `left_out` | + | 1 to 1,822 | 14,023 to 15,996 | 22,743 | 14022, 6747 | `31M6I6M1I4M2D4M1D6M4I6M` |
| `SRR10238607.522239` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1036399 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `left_out` | - | 1 to 1,815 | 11,305 to 13,277 | 24,707 | 11430, 11304 | `31M6I6M1I4M2D4M1D6M4I6M` |
| `SRR10238607.748364` | `other` | drawn, 6,278,754 to 6,279,135 | 1036440 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `left_out` | - | 1 to 1,822 | 17,703 to 19,676 | 27,287 | 7611, 17702 | `31M6I6M1I4M2D4M1D6M4I6M` |
| `SRR10238607.860743` | `other` | drawn, 6,278,754 to 6,279,135 | 1036455 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `left_out` | - | 1 to 1,822 | 13,697 to 15,667 | 27,127 | 11460, 13696 | `31M6I6M1I4M2D4M1D6M4I6M` |
| `SRR10238607.873040` | `other` | drawn, 6,278,754 to 6,279,135 | 1036735 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `other` | + | 259 to 1,633 | 9,968 to 11,379 | 22,743 | 9967, 11364 | `31M5D2M3D9M10D` |
| `SRR10238607.141839` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1036763 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `crossed` | - | 259 to 1,354 | 1 to 1,130 | 21,160 | 20030, 0 | `26M1D2M3D6M3D9M10D` |
| `SRR10238607.522239` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1036787 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `crossed` | - | 259 to 1,633 | 15,927 to 17,344 | 24,707 | 7363, 15926 | `26M1D2M3D6M3D9M10D` |
| `SRR10238607.748364` | `other` | drawn, 6,278,754 to 6,279,135 | 1036809 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `other` | - | 259 to 1,633 | 22,317 to 23,726 | 27,287 | 3561, 22316 | `26M1D4M5D2M3D9M10D` |
| `SRR10238607.860743` | `other` | drawn, 6,278,754 to 6,279,135 | 1036817 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `other` | - | 259 to 1,633 | 18,318 to 19,729 | 27,127 | 7398, 18317 | `31M5D2M3D9M10D` |
| `SRR10238607.873040` | `other` | drawn, 6,278,754 to 6,279,135 | 1045716 | 0 | `lcl|NC_004354.4_mrna_NM_167065.3_1601` | 1 | `other` | + | 1 to 1,260 | 10,082 to 11,379 | 22,743 | 10081, 11364 | `31M5D2M3D9M10D` |
| `SRR10238607.141839` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1045771 | 0 | `lcl|NC_004354.4_mrna_NM_167065.3_1601` | 1 | `crossed` | - | 1 to 981 | 1 to 1,017 | 21,160 | 20143, 0 | `26M1D2M3D6M3D9M10D` |
| `SRR10238607.522239` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1045817 | 0 | `lcl|NC_004354.4_mrna_NM_167065.3_1601` | 1 | `crossed` | - | 1 to 1,260 | 15,927 to 17,231 | 24,707 | 7476, 15926 | `26M1D2M3D6M3D9M10D` |
| `SRR10238607.860743` | `other` | drawn, 6,278,754 to 6,279,135 | 1045877 | 0 | `lcl|NC_004354.4_mrna_NM_167065.3_1601` | 1 | `other` | - | 1 to 1,260 | 18,318 to 19,615 | 27,127 | 7512, 18317 | `31M5D2M3D9M10D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `26M1D2M3D6M3D9M10D` (4 rows); `other`: `31M5D2M3D9M10D` (4 rows), `26M1D4M5D2M3D9M10D` (1 row); `left_out`: `31M6I6M1I4M2D4M1D6M4I6M` (4 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.141839` | 0 | 4451 | `NC_004354.4` | 6,282,575 to 6,303,762 | + | 1 to 21,160 | 21,160 | 60 | primary |
| `SRR10238607.522239` | 0 | 4332 | `NC_004354.4` | 6,266,391 to 6,291,068 | + | 1 to 24,703 | 24,707 | 60 | primary |
| `SRR10238607.748364` | 0 | 4287 | `NC_004354.4` | 6,259,941 to 6,287,274 | + | 1 to 27,287 | 27,287 | 60 | primary |
| `SRR10238607.860743` | 0 | 4312 | `NC_004354.4` | 6,263,963 to 6,291,108 | + | 1 to 27,127 | 27,127 | 60 | primary |
| `SRR10238607.873040` | 0 | 4370 | `NC_004354.4` | 6,270,917 to 6,293,693 | - | 1 to 22,743 | 22,743 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.141839` (`crossed`): 1 record on `NC_004354.4` +, read bases 1 to 21,160. **[ran]**
- `SRR10238607.748364` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 27,287. **[ran]**
- `SRR10238607.522239` (`crossed`): 1 record on `NC_004354.4` +, read bases 1 to 24,703. **[ran]**
- `SRR10238607.860743` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 27,127. **[ran]**
- `SRR10238607.873040` (`other`): 1 record on `NC_004354.4` -, read bases 1 to 22,743. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 159: `CG12359`, `NC_004354.4`, 19,203,992 to 19,204,063 (`draw`, `flank`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 179 | 179 | 0 | 0 | 0 | 167 | 12 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 179 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 201 | 0 | 0 | 158 | 88.3% |
| `other` | none | . | 0 | 0 | 1 | 9 | 5.0% |
| `crossed` | both | D | 209 | 0 | 0 | 7 | 3.9% |
| `other` | none | . | 0 | 0 | 2 | 3 | 1.7% |
| `crossed` | both | D | 200 | 0 | 0 | 2 | 1.1% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 201, 0 read bases inserted between the two bases, smaller flank 0. It has 158 of the 179 molecules (88.3%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 179 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 201 | 0 | 0 | `elsewhere` | 158 |
| `other` | none | . | 0 | 0 | 1 | `elsewhere` | 9 |
| `crossed` | both | D | 209 | 0 | 0 | `elsewhere` | 7 |
| `other` | none | . | 0 | 0 | 2 | `elsewhere` | 3 |
| `crossed` | both | D | 200 | 0 | 0 | `elsewhere` | 2 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `another_contig` | 167 |
| `other` | `another_contig` | 12 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 179 molecules, 0 have five aligned bases on each side on a row that counts, 12 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 4 `crossed`, 1 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.624967` | `crossed` | drawn, 19,203,992 to 19,204,063 | 4579201 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `crossed` | + | 2,874 to 5,100 | 12,980 to 15,044 | 21,626 | 12979, 6582 | `35D9M6D10M` |
| `SRR10238607.135654` | `crossed` | drawn, 19,203,992 to 19,204,063 | 4579253 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `crossed` | - | 2,874 to 5,055 | 6,495 to 8,510 | 25,332 | 16822, 6494 | `35D9M6D10M` |
| `SRR10238607.464360` | `crossed` | drawn, 19,203,992 to 19,204,063 | 4579279 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `crossed` | - | 2,874 to 5,041 | 24,872 to 26,862 | 28,767 | 1905, 24871 | `35D14M1I3M1I7M1D` |
| `SRR10238607.555206` | `crossed` | drawn, 19,203,992 to 19,204,063 | 4579293 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `crossed` | - | 2,874 to 5,100 | 24,271 to 26,340 | 27,493 | 1153, 24270 | `35D9M6D10M` |
| `SRR10238607.898036` | `other` | drawn, 19,203,992 to 19,204,063 | 4579320 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `other` | - | 2,874 to 5,100 | 13,667 to 15,734 | 19,706 | 3972, 13666 | `28D17M2I2M6I13M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `35D9M6D10M` (3 rows), `35D14M1I3M1I7M1D` (1 row); `other`: `28D17M2I2M6I13M` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.135654` | 0 | 18513 | `NT_033779.5` | 1 to 16,108 | - | 1 to 15,803 | 25,332 | 60 | primary |
| `SRR10238607.135654` | 0 | 46112 | `NT_037436.4` | 231 to 15,198 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 46182 | `NT_037436.4` | 1,147 to 16,110 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 46235 | `NT_037436.4` | 1,605 to 16,568 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 46279 | `NT_037436.4` | 2,063 to 17,026 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 46388 | `NT_037436.4` | 3,433 to 18,400 | - | 10,867 to 23,008 | 25,332 | 0 | supplementary |
| `SRR10238607.135654` | 0 | 46469 | `NT_037436.4` | 4,807 to 19,771 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 82655 | `NW_007931112.1` | 11,176 to 13,144 | - | 23,009 to 24,974 | 25,332 | 15 | supplementary |
| `SRR10238607.464360` | 0 | 18644 | `NT_033779.5` | 5,656 to 34,516 | - | 1 to 28,767 | 28,767 | 60 | primary |
| `SRR10238607.555206` | 0 | 18649 | `NT_033779.5` | 6,418 to 33,075 | - | 1 to 27,493 | 27,493 | 60 | primary |
| `SRR10238607.624967` | 0 | 18479 | `NT_033779.5` | 1 to 16,229 | + | 5,408 to 21,626 | 21,626 | 60 | primary |
| `SRR10238607.624967` | 0 | 46263 | `NT_037436.4` | 1,847 to 12,450 | + | 1 to 10,609 | 21,626 | 0 | secondary |
| `SRR10238607.624967` | 0 | 46513 | `NT_037436.4` | 9,163 to 19,771 | + | 1 to 10,609 | 21,626 | 1 | supplementary |
| `SRR10238607.624967` | 0 | 46517 | `NT_037436.4` | 9,621 to 19,828 | + | 1 to 10,205 | 21,626 | 0 | secondary |
| `SRR10238607.624967` | 0 | 46523 | `NT_037436.4` | 10,079 to 19,828 | + | 1 to 9,749 | 21,626 | 0 | secondary |
| `SRR10238607.624967` | 0 | 46531 | `NT_037436.4` | 10,537 to 19,828 | + | 1 to 9,293 | 21,626 | 0 | secondary |
| `SRR10238607.624967` | 0 | 46538 | `NT_037436.4` | 10,995 to 19,828 | + | 1 to 8,835 | 21,626 | 0 | secondary |
| `SRR10238607.898036` | 0 | 18622 | `NT_033779.5` | 3,603 to 23,317 | - | 1 to 19,700 | 19,706 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.624967` (`crossed`): 7 records on `NT_033779.5` + and `NT_037436.4` +, read bases 5,408 to 21,626, 1 to 10,609, 1 to 10,609, 1 to 10,205, 1 to 9,749, 1 to 9,293, 1 to 8,835. **[ran]**
- `SRR10238607.898036` (`other`): 1 record on `NT_033779.5` -, read bases 1 to 19,700. **[ran]**
- `SRR10238607.555206` (`crossed`): 1 record on `NT_033779.5` -, read bases 1 to 27,493. **[ran]**
- `SRR10238607.135654` (`crossed`): 8 records on `NT_033779.5` - and `NT_037436.4` - and `NW_007931112.1` -, read bases 1 to 15,803, 10,867 to 23,008, 10,867 to 23,008, 10,867 to 23,008, 10,867 to 23,008, 10,867 to 23,008, 10,867 to 23,008, 23,009 to 24,974. **[ran]**
- `SRR10238607.464360` (`crossed`): 1 record on `NT_033779.5` -, read bases 1 to 28,767. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

### The stratum `underhalf`

#### Line 661: `CG32580`, `NC_004354.4`, 16,048,677 to 16,049,412 (`draw`, `underhalf`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 616 | 616 | 265 | 239 | 0 | 351 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 616 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | mixed | mixed | mixed | mixed | mixed | 216 | 35.1% |
| `crossed` | both | D | 131 | 0 | 0 | 134 | 21.8% |
| `direct` | mixed | mixed | mixed | mixed | mixed | 128 | 20.8% |
| `direct` | none | . | 0 | 0 | 5+ | 111 | 18.0% |
| `direct` | none | . | 0 | 2 | 5+ | 23 | 3.7% |
| `direct` | none | . | 0 | 3 | 5+ | 2 | 0.3% |
| `direct` | none | . | 0 | 1 | 5+ | 1 | 0.2% |
| `crossed` | both | D | 132 | 0 | 0 | 1 | 0.2% |

The pattern with the most molecules: `crossed` molecules whose rows of that class have more than one pattern (`mixed`). It has 216 of the 616 molecules (35.1%), and it is no one pattern. 344 molecules are `mixed`. **[ran]**

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 23,791 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 132 | 0 | 0 | `elsewhere` | 9,734 |
| `crossed` | both | D | 131 | 0 | 0 | `elsewhere` | 8,800 |
| `other` | none | . | 0 | 0 | 1 | `elsewhere` | 1,058 |
| `left_out` | both | D | 132 | 0 | 0 | `parent_with_intron` | 832 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 503 |
| `crossed` | both | D | 133 | 0 | 0 | `elsewhere` | 444 |
| `crossed` | both | D | 131 | 0 | 0 | `unclear` | 318 |
| `crossed` | both | D | 132 | 0 | 0 | `not_aligned` | 188 |
| `crossed` | both | D | 130 | 0 | 0 | `elsewhere` | 187 |
| `crossed` | both | D | 131 | 0 | 0 | `not_aligned` | 177 |
| `crossed` | both | D | 200 | 0 | 0 | `unclear` | 163 |
| `crossed` | both | D | 177 | 0 | 0 | `unclear` | 150 |
| `crossed` | both | D | 132 | 0 | 0 | `unclear` | 144 |
| `direct` | none | . | 0 | 2 | 5+ | `elsewhere` | 112 |
| `direct` | none | . | 0 | 3 | 5+ | `elsewhere` | 109 |
| `left_out` | none | . | 0 | 0 | 1 | `parent_with_intron` | 108 |
| `other` | none | . | 0 | 0 | 2 | `elsewhere` | 81 |
| `other` | none | . | 0 | 0 | 1 | `not_aligned` | 74 |
| `crossed` | both | D | 417 | 0 | 0 | `elsewhere` | 66 |
| `crossed` | both | D | 127 | 0 | 0 | `elsewhere` | 57 |
| `left_out` | both | D | 131 | 0 | 0 | `parent_with_intron` | 56 |
| `crossed` | both | D | 134 | 0 | 0 | `elsewhere` | 47 |
| `crossed` | both | D | 177 | 0 | 0 | `elsewhere` | 35 |
| `crossed` | both | D | 129 | 0 | 0 | `elsewhere` | 34 |
| `crossed` | both | D | 133 | 0 | 0 | `not_aligned` | 34 |
| `crossed` | both | D | 126 | 0 | 0 | `elsewhere` | 33 |
| `crossed` | both | D | 130 | 0 | 0 | `not_aligned` | 31 |
| `crossed` | both | D | 133 | 0 | 0 | `unclear` | 24 |
| `left_out` | both | D | 133 | 0 | 0 | `parent_with_intron` | 24 |
| `left_out` | none | . | 0 | 0 | 2 | `parent_with_intron` | 20 |
| `direct` | none | . | 0 | 0 | 5+ | `not_aligned` | 19 |
| `direct` | none | . | 0 | 0 | 5+ | `unclear` | 19 |
| `crossed` | both | D | 416 | 0 | 0 | `elsewhere` | 15 |
| `crossed` | both | D | 134 | 0 | 0 | `not_aligned` | 11 |
| `other` | none | . | 0 | 0 | 1 | `unclear` | 11 |
| `crossed` | both | D | 177 | 0 | 0 | `not_aligned` | 9 |
| `direct` | none | . | 0 | 2 | 5+ | `unclear` | 6 |
| `other` | before | . | 131 | 0 | 0 | `elsewhere` | 6 |
| `crossed` | both | D | 128 | 0 | 0 | `elsewhere` | 5 |
| `crossed` | both | D | 462 | 0 | 0 | `unclear` | 5 |
| `crossed` | both | D | 130 | 0 | 0 | `unclear` | 4 |
| `crossed` | both | D | 135 | 0 | 0 | `elsewhere` | 4 |
| `other` | before | . | 133 | 0 | 0 | `elsewhere` | 4 |
| `crossed` | both | D | 201 | 0 | 0 | `unclear` | 3 |
| `direct` | none | . | 0 | 3 | 5+ | `not_aligned` | 2 |
| `crossed` | both | D | 122 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 125 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 128 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 178 | 0 | 0 | `unclear` | 2 |
| `crossed` | both | D | 418 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 703 | 0 | 0 | `elsewhere` | 2 |
| `left_out` | both | D | 417 | 0 | 0 | `parent_with_intron` | 2 |
| `direct` | none | . | 0 | 1 | 5+ | `elsewhere` | 1 |
| `direct` | none | . | 0 | 1 | 5+ | `unclear` | 1 |
| `crossed` | both | D | 125 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 127 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 129 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 134 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 148 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 199 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 485 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 701 | 0 | 0 | `elsewhere` | 1 |
| `left_out` | both | D | 418 | 0 | 0 | `parent_with_intron` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `gene_contig` | 245 |
| `direct` | `unplaced` | 13 |
| `direct` | `conflicting` | 7 |
| `crossed` | `gene_contig` | 293 |
| `crossed` | `conflicting` | 58 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 616 molecules, 265 have five aligned bases on each side on a row that counts, 375 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 3 `direct`, 2 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

**The 5 examples of this intron have 138 rows, each of a transcript record of its own:** `SRR10238607.664744` 13, `SRR10238607.641148` 6, `SRR10238607.358854` 6, `SRR10238607.925991` 38, `SRR10238607.4856` 75. All of them are in `long/inspect.transcript_records.tsv`, one line each, with the whole CIGAR. Here the rows that agree in every column shown are one line, with the number of records, the lowest first base and the highest last base of those records on the transcript, and the lowest first and the highest last read base that they align. Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Mate | Transcript | Junction | Class of the row | Strand | Records | Bases of the transcript, over the records | Read bases aligned, over the records | Read length | `at_the_junction` |
|---|---|---|---:|---|---:|---|---|---:|---|---|---:|---|
| `SRR10238607.664744` | `crossed` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | + | 13 | 31,533 to 43,770 | 2 to 8,501 | 20,918 | `60D` |
| `SRR10238607.641148` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | + | 5 | 31,674 to 41,322 | 2,625 to 9,702 | 23,300 | `60D` |
| `SRR10238607.4856` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | + | 64 | 32,307 to 45,460 | 1 to 19,300 | 23,431 | `60D` |
| `SRR10238607.641148` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | + | 1 | 32,797 to 40,496 | 1,982 to 9,408 | 23,300 | `1M1D10M1D12M3I1M2I17M1D4M4D4M4D` |
| `SRR10238607.4856` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `left_out` | + | 3 | 33,079 to 45,460 | 5,107 to 17,876 | 23,431 | `60D` |
| `SRR10238607.925991` | `crossed` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | + | 36 | 33,396 to 48,296 | 1 to 9,964 | 28,919 | `60D` |
| `SRR10238607.358854` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | - | 3 | 33,476 to 39,099 | 2 to 8,348 | 21,254 | `60D` |
| `SRR10238607.4856` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `other` | + | 7 | 33,592 to 44,733 | 9,773 to 18,574 | 23,431 | `29D31M` |
| `SRR10238607.358854` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | - | 1 | 33,740 to 40,559 | 2 to 6,680 | 21,254 | `1M1D8M3D12M1D4M2I2M1I7M2D5M1I7M66I7M` |
| `SRR10238607.4856` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | + | 1 | 35,391 to 40,384 | 1,096 to 6,292 | 23,431 | `5M1D6M6D2M1D2M3D11M1I5M1I6M6D3M3D` |
| `SRR10238607.358854` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | - | 1 | 35,391 to 41,424 | 787 to 6,739 | 21,254 | `1M1D10M1D10M1D6M2I2M1I21M65I7M` |
| `SRR10238607.358854` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | - | 1 | 35,676 to 37,956 | 6,100 to 8,348 | 21,254 | `2M4D8M2I4M1D2M2I2M2D10M1I4M1D12M6I3M2D1M1D1M` |
| `SRR10238607.925991` | `crossed` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `left_out` | + | 2 | 36,298 to 43,750 | 1 to 6,564 | 28,919 | `60D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `1M1D10M1D10M1D6M2I2M1I21M65I7M` (1 row), `1M1D10M1D12M3I1M2I17M1D4M4D4M4D` (1 row), `1M1D8M3D12M1D4M2I2M1I7M2D5M1I7M66I7M` (1 row), `2M4D8M2I4M1D2M2I2M2D10M1I4M1D12M6I3M2D1M1D1M` (1 row), `5M1D6M6D2M1D2M3D11M1I5M1I6M6D3M3D` (1 row); `crossed`: `60D` (121 rows); `other`: `29D31M` (7 rows); `left_out`: `60D` (5 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.358854` | 0 | 10188 | `NC_004354.4` | 16,000,249 to 16,024,760 | - | 1 to 21,254 | 21,254 | 60 | primary |
| `SRR10238607.4856` | 0 | 10743 | `NC_004354.4` | 16,039,022 to 16,061,626 | + | 1 to 23,431 | 23,431 | 60 | primary |
| `SRR10238607.641148` | 0 | 10297 | `NC_004354.4` | 16,010,605 to 16,015,609 | + | 1 to 4,999 | 23,300 | 60 | supplementary |
| `SRR10238607.641148` | 0 | 10409 | `NC_004354.4` | 16,015,727 to 16,031,907 | + | 5,373 to 23,300 | 23,300 | 60 | primary |
| `SRR10238607.664744` | 0 | 10556 | `NC_004354.4` | 16,023,031 to 16,045,442 | + | 2 to 20,918 | 20,918 | 60 | primary |
| `SRR10238607.925991` | 0 | 10842 | `NC_004354.4` | 16,047,918 to 16,055,785 | + | 1 to 6,564 | 28,919 | 60 | supplementary |
| `SRR10238607.925991` | 0 | 10886 | `NC_004354.4` | 16,055,513 to 16,079,514 | + | 5,153 to 28,919 | 28,919 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.664744` (`crossed`): 1 record on `NC_004354.4` +, read bases 2 to 20,918. **[ran]**
- `SRR10238607.641148` (`direct`): 2 records on `NC_004354.4` +, read bases 1 to 4,999, 5,373 to 23,300. **[ran]**
- `SRR10238607.358854` (`direct`): 1 record on `NC_004354.4` -, read bases 1 to 21,254. **[ran]**
- `SRR10238607.925991` (`crossed`): 2 records on `NC_004354.4` +, read bases 1 to 6,564, 5,153 to 28,919. **[ran]**
- `SRR10238607.4856` (`direct`): 1 record on `NC_004354.4` +, read bases 1 to 23,431. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 3 direct examples have `1M1D10M1D10M1D6M2I2M1I21M65I7M`, `1M1D10M1D12M3I1M2I17M1D4M4D4M4D`, `1M1D8M3D12M1D4M2I2M1I7M2D5M1I7M66I7M`, `29D31M`, `2M4D8M2I4M1D2M2I2M2D10M1I4M1D12M6I3M2D1M1D1M`, `5M1D6M6D2M1D2M3D11M1I5M1I6M6D3M3D`, `60D`, and those of the 2 others have `60D` (1 of these is in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

#### Line 335: `CG1651`, `NC_004353.4`, 115,203 to 115,257 (`draw`, `underhalf`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 492 | 492 | 224 | 224 | 0 | 155 | 113 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 492 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `direct` | none | . | 0 | 0 | 5+ | 224 | 45.5% |
| `other` | none | . | 0 | 0 | 1 | 113 | 23.0% |
| `crossed` | both | D | 38 | 0 | 0 | 106 | 21.5% |
| `crossed` | both | D | 34 | 0 | 0 | 49 | 10.0% |

The pattern with the most molecules: class `direct`: neither base lacks a read base, not crossed, gap 0, 0 read bases inserted between the two bases, smaller flank 5+. It has 224 of the 492 molecules (45.5%), so **no one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]**

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 645 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 374 |
| `other` | none | . | 0 | 0 | 1 | `elsewhere` | 113 |
| `crossed` | both | D | 38 | 0 | 0 | `elsewhere` | 106 |
| `crossed` | both | D | 34 | 0 | 0 | `elsewhere` | 49 |
| `direct` | none | . | 0 | 0 | 5+ | `not_aligned` | 3 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 221 |
| `direct` | `unplaced` | 3 |
| `crossed` | `another_contig` | 155 |
| `other` | `another_contig` | 113 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 492 molecules, 224 have five aligned bases on each side on a row that counts, 337 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 2 `direct`, 2 `crossed`, 1 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.692786` | `other` | drawn, 115,203 to 115,257 | 16166153 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `other` | + | 5,211 to 5,777 | 18,570 to 19,012 | 22,892 | 18569, 3880 | `29D31M` |
| `SRR10238607.774783` | `crossed` | drawn, 115,203 to 115,257 | 16167910 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `crossed` | - | 5,211 to 5,777 | 4,310 to 4,818 | 25,613 | 20795, 4309 | `16M38D6M` |
| `SRR10238607.697750` | `crossed` | drawn, 115,203 to 115,257 | 16168861 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `crossed` | + | 5,384 to 5,765 | 21,033 to 21,380 | 22,066 | 21032, 686 | `25M34D1M` |
| `SRR10238607.398793` | `direct` | drawn, 115,203 to 115,257 | 16168947 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `direct` | + | 5,510 to 5,777 | 9,591 to 9,866 | 27,875 | 9590, 18009 | `29M4I4M5I27M` |
| `SRR10238607.400176` | `direct` | drawn, 115,203 to 115,257 | 16169049 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `direct` | - | 5,510 to 5,777 | 14,503 to 14,779 | 26,094 | 11315, 14502 | `29M4I4M5I27M` |
| `SRR10238607.400176` | `direct` | drawn, 115,203 to 115,257 | 16169138 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `direct` | + | 5,554 to 5,777 | 11,136 to 11,368 | 26,094 | 11135, 14726 | `29M4I4M5I27M` |
| `SRR10238607.398793` | `direct` | drawn, 115,203 to 115,257 | 16169216 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `direct` | - | 5,554 to 5,777 | 12,995 to 13,227 | 27,875 | 14648, 12994 | `29M4I4M5I27M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `29M4I4M5I27M` (4 rows); `crossed`: `16M38D6M` (1 row), `25M34D1M` (1 row); `other`: `29D31M` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.398793` | 0 | 4252 | `NC_004354.4` | 6,174,937 to 6,179,018 | + | 1 to 4,098 | 27,875 | 0 | secondary |
| `SRR10238607.398793` | 0 | 25637 | `NT_033779.5` | 13,452,818 to 13,456,908 | + | 1 to 4,106 | 27,875 | 0 | secondary |
| `SRR10238607.398793` | 0 | 29863 | `NT_033779.5` | 21,393,955 to 21,418,952 | + | 4,093 to 27,866 | 27,875 | 60 | primary |
| `SRR10238607.398793` | 0 | 58501 | `NT_037436.4` | 22,812,265 to 22,816,342 | - | 1 to 4,098 | 27,875 | 0 | secondary |
| `SRR10238607.398793` | 0 | 59079 | `NT_037436.4` | 23,160,497 to 23,164,588 | + | 1 to 4,098 | 27,875 | 0 | secondary |
| `SRR10238607.398793` | 0 | 59110 | `NT_037436.4` | 23,169,265 to 23,173,356 | + | 1 to 4,098 | 27,875 | 1 | supplementary |
| `SRR10238607.398793` | 0 | 63453 | `NT_033777.3` | 4,258,623 to 4,262,701 | - | 1 to 4,098 | 27,875 | 0 | secondary |
| `SRR10238607.400176` | 0 | 29815 | `NT_033779.5` | 21,388,106 to 21,414,204 | - | 3 to 26,094 | 26,094 | 60 | primary |
| `SRR10238607.692786` | 0 | 32839 | `NT_033778.4` | 2,063,350 to 2,086,242 | + | 1 to 22,892 | 22,892 | 60 | primary |
| `SRR10238607.697750` | 0 | 83430 | `NW_007931083.1` | 15,979 to 38,046 | - | 1 to 22,066 | 22,066 | 60 | primary |
| `SRR10238607.774783` | 0 | 61050 | `NT_033777.3` | 799,896 to 825,535 | + | 1 to 25,613 | 25,613 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.697750` (`crossed`): 1 record on `NW_007931083.1` -, read bases 1 to 22,066. **[ran]**
- `SRR10238607.692786` (`other`): 1 record on `NT_033778.4` +, read bases 1 to 22,892. **[ran]**
- `SRR10238607.400176` (`direct`): 1 record on `NT_033779.5` -, read bases 3 to 26,094. **[ran]**
- `SRR10238607.398793` (`direct`): 7 records on `NC_004354.4` + and `NT_033777.3` - and `NT_033779.5` + and `NT_037436.4` + and `NT_037436.4` -, read bases 1 to 4,098, 1 to 4,106, 4,093 to 27,866, 1 to 4,098, 1 to 4,098, 1 to 4,098, 1 to 4,098. **[ran]**
- `SRR10238607.774783` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 25,613. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 2 direct examples have `29M4I4M5I27M`, and those of the 3 others have `16M38D6M`, `25M34D1M`, `29D31M` (none in both); the number of genome records by mate: not the same in the two groups; the contigs of the genome records: not the same in the two groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

#### Line 148: `CG12101`, `NC_004354.4`, 11,111,412 to 11,111,474 (`draw`, `underhalf`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 335 | 335 | 139 | 139 | 196 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 335 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | 194 | 57.9% |
| `direct` | none | . | 0 | 0 | 5+ | 139 | 41.5% |
| `possible_shift` | after | . | 1 | 0 | 5+ | 1 | 0.3% |
| `possible_shift` | before | . | 2 | 0 | 5+ | 1 | 0.3% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+. It has 194 of the 335 molecules (57.9%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]**

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 670 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | `elsewhere` | 388 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 278 |
| `possible_shift` | after | . | 1 | 0 | 5+ | `elsewhere` | 2 |
| `possible_shift` | before | . | 2 | 0 | 5+ | `elsewhere` | 2 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 139 |
| `possible_shift` | `another_contig` | 196 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 335 molecules, 335 have five aligned bases on each side on a row that counts, 139 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 2 `direct`, 3 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.1045190` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819030 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `possible_shift` | + | 215 to 1,784 | 267 to 1,836 | 20,305 | 266, 18469 | `13M1I16M1D4M1I26M` |
| `SRR10238607.303892` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819058 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `possible_shift` | - | 215 to 1,784 | 12,632 to 14,201 | 20,986 | 6785, 12631 | `13M1I16M1D4M1I26M` |
| `SRR10238607.468786` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819073 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `possible_shift` | - | 215 to 1,784 | 18,931 to 20,499 | 22,961 | 2462, 18930 | `13M1I16M1D4M1I26M` |
| `SRR10238607.452743` | `direct` | drawn, 11,111,412 to 11,111,474 | 1819153 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `direct` | + | 222 to 1,783 | 24,896 to 26,459 | 26,638 | 24895, 179 | `9M1D3M2D5M1D3M4I3M3I5M3D25M` |
| `SRR10238607.524858` | `direct` | drawn, 11,111,412 to 11,111,474 | 1819222 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `direct` | - | 222 to 1,783 | 3,444 to 5,006 | 24,222 | 19216, 3443 | `9M1D3M2D5M1D3M4I3M3I5M3D25M` |
| `SRR10238607.1045190` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819523 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `possible_shift` | + | 186 to 1,755 | 267 to 1,836 | 20,305 | 266, 18469 | `13M1I16M1D4M1I26M` |
| `SRR10238607.303892` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819551 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `possible_shift` | - | 186 to 1,755 | 12,632 to 14,201 | 20,986 | 6785, 12631 | `13M1I16M1D4M1I26M` |
| `SRR10238607.468786` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819566 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `possible_shift` | - | 186 to 1,755 | 18,931 to 20,499 | 22,961 | 2462, 18930 | `13M1I16M1D4M1I26M` |
| `SRR10238607.452743` | `direct` | drawn, 11,111,412 to 11,111,474 | 1819646 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `direct` | + | 193 to 1,754 | 24,896 to 26,459 | 26,638 | 24895, 179 | `9M1D3M2D5M1D3M4I3M3I5M3D25M` |
| `SRR10238607.524858` | `direct` | drawn, 11,111,412 to 11,111,474 | 1819715 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `direct` | - | 193 to 1,754 | 3,444 to 5,006 | 24,222 | 19216, 3443 | `9M1D3M2D5M1D3M4I3M3I5M3D25M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `9M1D3M2D5M1D3M4I3M3I5M3D25M` (4 rows); `possible_shift`: `13M1I16M1D4M1I26M` (6 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.1045190` | 0 | 21091 | `NT_033779.5` | 5,668,758 to 5,689,072 | + | 2 to 20,305 | 20,305 | 60 | primary |
| `SRR10238607.303892` | 0 | 21028 | `NT_033779.5` | 5,662,236 to 5,683,225 | - | 1 to 20,986 | 20,986 | 60 | primary |
| `SRR10238607.452743` | 0 | 19081 | `NT_033779.5` | 703,643 to 730,314 | + | 1 to 26,638 | 26,638 | 60 | primary |
| `SRR10238607.468786` | 0 | 21073 | `NT_033779.5` | 5,666,564 to 5,689,557 | - | 1 to 22,961 | 22,961 | 60 | primary |
| `SRR10238607.524858` | 0 | 19096 | `NT_033779.5` | 709,336 to 733,576 | - | 1 to 24,222 | 24,222 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.1045190` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 2 to 20,305. **[ran]**
- `SRR10238607.452743` (`direct`): 1 record on `NT_033779.5` +, read bases 1 to 26,638. **[ran]**
- `SRR10238607.524858` (`direct`): 1 record on `NT_033779.5` -, read bases 1 to 24,222. **[ran]**
- `SRR10238607.303892` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 20,986. **[ran]**
- `SRR10238607.468786` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 22,961. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 2 direct examples have `9M1D3M2D5M1D3M4I3M3I5M3D25M`, and those of the 3 others have `13M1I16M1D4M1I26M` (none in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: the same sets of values in both groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)


## 8. Part L: the one joint failure

The one intron that only the two parts of the condition together take. It is no part of the draw of twelve. **[read]** (the specification)

#### Line 669: `CG32602`, `NC_004354.4`, 14,282,191 to 14,282,248 (`singleton`, `joint`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 162 | 162 | 4 | 4 | 1 | 151 | 6 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 162 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | mixed | mixed | mixed | mixed | mixed | 146 | 90.1% |
| `direct` | none | . | 0 | 0 | 5+ | 4 | 2.5% |
| `other` | before | . | 14 | 0 | 0 | 3 | 1.9% |
| `other` | none | . | 0 | 0 | 3 | 3 | 1.9% |
| `crossed` | both | D | 21 | 0 | 0 | 2 | 1.2% |
| `crossed` | both | D | 6 | 0 | 3 | 2 | 1.2% |
| `possible_shift` | after | . | 1 | 0 | 5+ | 1 | 0.6% |
| `crossed` | both | D | 59 | 0 | 0 | 1 | 0.6% |

The pattern with the most molecules: `crossed` molecules whose rows of that class have more than one pattern (`mixed`). It has 146 of the 162 molecules (90.1%), and it is no one pattern. 146 molecules are `mixed`. **[ran]**

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 12,561 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `other` | none | . | 0 | 0 | 3 | `elsewhere` | 2,667 |
| `crossed` | both | D | 21 | 0 | 0 | `elsewhere` | 2,175 |
| `crossed` | both | D | 6 | 0 | 3 | `elsewhere` | 1,244 |
| `other` | after | . | 18 | 0 | 0 | `elsewhere` | 813 |
| `crossed` | both | D | 56 | 0 | 0 | `elsewhere` | 539 |
| `other` | before | . | 14 | 0 | 0 | `elsewhere` | 510 |
| `other` | none | . | 0 | 0 | 3 | `not_aligned` | 507 |
| `crossed` | both | D | 6 | 0 | 3 | `unclear` | 405 |
| `left_out` | both | D | 6 | 0 | 3 | `parent_with_intron` | 389 |
| `other` | none | . | 0 | 0 | 3 | `unclear` | 307 |
| `crossed` | both | D | 21 | 0 | 0 | `unclear` | 299 |
| `crossed` | both | D | 6 | 0 | 3 | `not_aligned` | 278 |
| `other` | after | . | 18 | 0 | 0 | `unclear` | 269 |
| `crossed` | both | D | 13 | 0 | 0 | `elsewhere` | 221 |
| `crossed` | both | D | 61 | 0 | 0 | `elsewhere` | 190 |
| `crossed` | both | D | 59 | 0 | 0 | `elsewhere` | 187 |
| `left_out` | none | . | 0 | 0 | 3 | `parent_with_intron` | 146 |
| `other` | before | . | 14 | 0 | 0 | `unclear` | 128 |
| `left_out` | after | . | 18 | 0 | 0 | `parent_with_intron` | 116 |
| `crossed` | both | D | 21 | 0 | 0 | `not_aligned` | 93 |
| `crossed` | both | D | 61 | 0 | 0 | `unclear` | 80 |
| `other` | after | . | 18 | 0 | 0 | `not_aligned` | 78 |
| `crossed` | both | D | 99 | 0 | 0 | `elsewhere` | 76 |
| `crossed` | both | D | 22 | 0 | 0 | `elsewhere` | 48 |
| `crossed` | both | D | 6 | 0 | 5+ | `elsewhere` | 44 |
| `other` | after | . | 1 | 0 | 3 | `elsewhere` | 41 |
| `crossed` | both | D | 59 | 0 | 0 | `not_aligned` | 40 |
| `other` | after | . | 4 | 0 | 3 | `elsewhere` | 40 |
| `crossed` | both | D | 138 | 0 | 0 | `elsewhere` | 31 |
| `crossed` | both | D | 13 | 0 | 0 | `not_aligned` | 30 |
| `other` | after | . | 1 | 0 | 1 | `elsewhere` | 28 |
| `crossed` | both | D | 177 | 0 | 0 | `elsewhere` | 24 |
| `crossed` | both | D | 56 | 0 | 0 | `unclear` | 22 |
| `left_out` | both | D | 61 | 0 | 0 | `parent_with_intron` | 22 |
| `crossed` | both | D | 20 | 0 | 0 | `elsewhere` | 21 |
| `crossed` | both | D | 216 | 0 | 0 | `elsewhere` | 20 |
| `crossed` | both | D | 61 | 0 | 0 | `not_aligned` | 20 |
| `crossed` | both | D | 99 | 0 | 0 | `unclear` | 17 |
| `left_out` | both | D | 21 | 0 | 0 | `parent_with_intron` | 17 |
| `crossed` | both | D | 216 | 0 | 0 | `unclear` | 16 |
| `crossed` | both | D | 59 | 0 | 0 | `unclear` | 14 |
| `left_out` | after | . | 1 | 0 | 1 | `parent_with_intron` | 14 |
| `crossed` | both | D | 567 | 0 | 0 | `elsewhere` | 12 |
| `crossed` | both | D | 22 | 0 | 0 | `unclear` | 11 |
| `crossed` | both | D | 567 | 0 | 0 | `not_aligned` | 11 |
| `crossed` | both | D | 489 | 0 | 0 | `elsewhere` | 10 |
| `other` | after | . | 1 | 0 | 1 | `unclear` | 10 |
| `other` | before | . | 216 | 0 | 0 | `elsewhere` | 10 |
| `crossed` | both | D | 56 | 0 | 0 | `not_aligned` | 9 |
| `other` | before | . | 14 | 0 | 0 | `not_aligned` | 9 |
| `other` | none | . | 0 | 0 | 4 | `elsewhere` | 9 |
| `other` | none | . | 0 | 1 | 2 | `elsewhere` | 9 |
| `crossed` | both | D | 1074 | 0 | 0 | `not_aligned` | 8 |
| `other` | before | . | 60 | 0 | 0 | `elsewhere` | 8 |
| `left_out` | both | D | 5 | 0 | 2 | `parent_with_intron` | 8 |
| `crossed` | both | D | 99 | 0 | 0 | `not_aligned` | 7 |
| `other` | after | . | 1 | 0 | 1 | `not_aligned` | 7 |
| `left_out` | before | . | 294 | 0 | 0 | `parent_with_intron` | 7 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 6 |
| `crossed` | both | D | 138 | 0 | 0 | `unclear` | 6 |
| `crossed` | both | D | 255 | 0 | 0 | `unclear` | 6 |
| `crossed` | both | D | 294 | 0 | 0 | `elsewhere` | 6 |
| `crossed` | both | D | 6 | 0 | 5+ | `unclear` | 6 |
| `crossed` | both | D | 722 | 0 | 0 | `elsewhere` | 6 |
| `crossed` | both | D | 332 | 0 | 0 | `elsewhere` | 5 |
| `crossed` | both | D | 489 | 0 | 0 | `not_aligned` | 5 |
| `crossed` | both | D | 6 | 0 | 5+ | `not_aligned` | 5 |
| `other` | after | . | 61 | 0 | 0 | `elsewhere` | 5 |
| `crossed` | both | D | 20 | 0 | 0 | `unclear` | 4 |
| `crossed` | both | D | 606 | 0 | 0 | `elsewhere` | 4 |
| `other` | after | . | 1 | 0 | 3 | `unclear` | 4 |
| `other` | before | . | 2 | 0 | 4 | `elsewhere` | 4 |
| `other` | before | . | 294 | 0 | 0 | `elsewhere` | 4 |
| `left_out` | both | D | 59 | 0 | 0 | `parent_with_intron` | 4 |
| `crossed` | both | D | 10 | 0 | 2 | `elsewhere` | 3 |
| `crossed` | both | D | 1148 | 0 | 0 | `elsewhere` | 3 |
| `crossed` | both | D | 1150 | 0 | 0 | `elsewhere` | 3 |
| `crossed` | both | D | 13 | 0 | 0 | `unclear` | 3 |
| `crossed` | both | D | 20 | 0 | 0 | `not_aligned` | 3 |
| `crossed` | both | D | 255 | 0 | 0 | `elsewhere` | 3 |
| `other` | none | . | 0 | 0 | 2 | `elsewhere` | 3 |
| `other` | none | . | 0 | 1 | 2 | `unclear` | 3 |
| `left_out` | both | D | 99 | 0 | 0 | `parent_with_intron` | 3 |
| `crossed` | both | D | 1228 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 137 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 138 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 177 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 212 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 22 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 372 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 410 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 488 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 490 | 0 | 0 | `unclear` | 2 |
| `crossed` | both | D | 528 | 0 | 0 | `unclear` | 2 |
| `crossed` | both | D | 62 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 645 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 878 | 0 | 0 | `elsewhere` | 2 |
| `other` | before | . | 3 | 0 | 4 | `unclear` | 2 |
| `possible_shift` | after | . | 1 | 0 | 5+ | `elsewhere` | 1 |
| `crossed` | both | D | 1113 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 1149 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 1149 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 1227 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 1230 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 1305 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 135 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 139 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 1500 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 1500 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 1542 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 17 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 176 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 177 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 19 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 215 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 215 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 293 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 3 | 0 | 3 | `elsewhere` | 1 |
| `crossed` | both | D | 3 | 0 | 4 | `elsewhere` | 1 |
| `crossed` | both | D | 332 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 332 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 333 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 373 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 412 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 450 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 53 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 566 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 568 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 57 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 58 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 606 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 607 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 62 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 684 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 7 | 0 | 2 | `unclear` | 1 |
| `crossed` | both | D | 724 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 840 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 879 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 957 | 0 | 0 | `unclear` | 1 |
| `other` | after | . | 1 | 0 | 4 | `unclear` | 1 |
| `other` | after | . | 4 | 0 | 3 | `unclear` | 1 |
| `other` | after | . | 7 | 0 | 3 | `elsewhere` | 1 |
| `other` | before | . | 11 | 0 | 0 | `elsewhere` | 1 |
| `other` | before | . | 2 | 0 | 1 | `elsewhere` | 1 |
| `other` | before | . | 2 | 0 | 4 | `not_aligned` | 1 |
| `other` | before | . | 216 | 0 | 0 | `unclear` | 1 |
| `other` | before | . | 58 | 0 | 0 | `elsewhere` | 1 |
| `other` | before | . | 59 | 0 | 0 | `elsewhere` | 1 |
| `other` | before | . | 60 | 0 | 0 | `not_aligned` | 1 |
| `other` | none | . | 0 | 0 | 4 | `unclear` | 1 |
| `left_out` | before | . | 60 | 0 | 0 | `parent_with_intron` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `gene_contig` | 4 |
| `possible_shift` | `gene_contig` | 1 |
| `crossed` | `conflicting` | 80 |
| `crossed` | `gene_contig` | 71 |
| `other` | `gene_contig` | 4 |
| `other` | `unplaced` | 2 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 162 molecules, 21 have five aligned bases on each side on a row that counts, 157 have both boundary bases on a row that counts, and 17 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` for this intron: the pattern of the row with five aligned bases on each side beside the pattern of the row with both boundary bases, by molecule: **[ran]**

| Flank row: base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Boundary row: base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules |
|---|---|---:|---:|---|---|---|---:|---:|---|---:|
| after | . | 1 | 0 | 5+ | none | . | 0 | 0 | 3 | 1 |
| both | D | 6 | 0 | 5+ | mixed | mixed | mixed | mixed | mixed | 5 |
| both | D | 6 | 0 | 5+ | none | . | 0 | 0 | 3 | 11 |

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 2 `direct`, 1 `possible_shift`, 1 `crossed`, 1 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

**The 5 examples of this intron have 439 rows, each of a transcript record of its own:** `SRR10238607.848034` 117, `SRR10238607.513667` 142, `SRR10238607.792775` 2, `SRR10238607.975682` 43, `SRR10238607.310664` 135. All of them are in `long/inspect.transcript_records.tsv`, one line each, with the whole CIGAR. Here the rows that agree in every column shown are one line, with the number of records, the lowest first base and the highest last base of those records on the transcript, and the lowest first and the highest last read base that they align. Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Mate | Transcript | Junction | Class of the row | Strand | Records | Bases of the transcript, over the records | Read bases aligned, over the records | Read length | `at_the_junction` |
|---|---|---|---:|---|---:|---|---|---:|---|---|---:|---|
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 10 | 1 to 10,181 | 15,599 to 25,985 | 30,124 | `19M21D20M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 10 | 434 to 8,763 | 15,466 to 24,964 | 29,266 | `30M18D1M3D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 43 | 434 to 9,925 | 15,092 to 24,964 | 29,266 | `6M21D33M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 434 to 7,114 | 17,102 to 24,960 | 29,266 | `26M21D13M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 15 | 434 to 7,954 | 174 to 7,726 | 22,829 | `6M21D33M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 8 | 434 to 9,921 | 8,115 to 16,673 | 26,170 | `30M18D1M3D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 3 | 434 to 6,957 | 8,115 to 14,406 | 26,170 | `26M21D13M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 23 | 470 to 9,925 | 15,047 to 24,257 | 29,266 | `19M21D20M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 470 to 6,335 | 17,258 to 23,171 | 29,266 | `32D28M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 12 | 470 to 7,347 | 17,849 to 24,960 | 29,266 | `30M1D1M21D7M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 15 | 470 to 8,868 | 194 to 7,727 | 22,829 | `53D7M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 27 | 470 to 9,925 | 15 to 7,727 | 22,829 | `19M21D20M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 470 to 6,099 | 2,057 to 7,723 | 22,829 | `1D4M55D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `possible_shift` | + | 1 | 470 to 4,867 | 2,289 to 6,964 | 22,829 | `6M1I24M1D5M21D3M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 10 | 470 to 7,735 | 1 to 7,637 | 22,829 | `30M18D1M3D8M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 4 | 470 to 6,099 | 18,925 to 25,725 | 30,124 | `30M18D1M3D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 17 | 470 to 9,453 | 8,236 to 17,180 | 26,170 | `30M1D3M21D5M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 22 | 470 to 9,921 | 8,478 to 18,033 | 26,170 | `6M21D33M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 9 | 476 to 9,926 | 16,379 to 25,211 | 30,124 | `6M21D33M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 2 | 476 to 7,308 | 9,365 to 16,509 | 26,170 | `12M48D` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 23 | 476 to 9,925 | 8,117 to 18,033 | 26,170 | `19M21D20M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 5 | 485 to 6,558 | 1,916 to 7,699 | 22,829 | `6M7D3M14D30M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `left_out` | - | 8 | 507 to 9,046 | 8,564 to 17,373 | 26,170 | `6M21D33M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 7 | 513 to 9,067 | 8,115 to 18,028 | 26,170 | `6M7D3M14D30M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 13 | 546 to 9,531 | 37 to 7,430 | 22,829 | `28M6D3M15D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 18 | 569 to 9,925 | 15,202 to 24,960 | 29,266 | `28M6D3M15D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `left_out` | + | 2 | 746 to 6,284 | 16,521 to 21,838 | 29,266 | `30M18D1M3D8M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 865 to 5,278 | 3,107 to 7,727 | 22,829 | `10M21D29M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 3 | 893 to 7,487 | 17,642 to 24,359 | 29,266 | `6M7D3M14D4M1D25M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `direct` | + | 1 | 1,041 to 6,270 | 20,185 to 25,428 | 30,124 | `2M7D2M10D3M3D22M1I11M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 1,100 to 9,925 | 15,047 to 21,618 | 29,266 | `19M41D` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 2 | 1,195 to 6,396 | 18,834 to 24,189 | 30,124 | `27D33M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 1,247 to 7,854 | 16,182 to 22,216 | 30,124 | `1D4M55D` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 14 | 1,303 to 9,923 | 8,178 to 17,753 | 26,170 | `1D4M55D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 1,335 to 7,311 | 85 to 5,970 | 22,829 | `1D5M7D3M14D30M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `left_out` | + | 10 | 1,348 to 10,181 | 17,044 to 25,220 | 29,266 | `28M6D3M15D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 3 | 1,360 to 7,431 | 18,615 to 24,225 | 29,266 | `6M7D3M14D30M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 5 | 1,412 to 9,921 | 16,074 to 24,673 | 30,124 | `28M6D3M15D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 14 | 1,448 to 9,925 | 8,326 to 17,938 | 26,170 | `28M6D3M15D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 1,607 to 9,925 | 15,047 to 20,912 | 29,266 | `60D` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 1,621 to 5,218 | 10,006 to 13,658 | 26,170 | `5M2D3M4D2M14D30M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `direct` | - | 2 | 1,623 to 9,623 | 9,351 to 17,119 | 26,170 | `2M7D2M10D3M3D25M1D7M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 5 | 1,631 to 9,923 | 16,003 to 23,908 | 29,266 | `1D4M55D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 3 | 1,681 to 10,181 | 1 to 7,983 | 22,829 | `27D33M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `left_out` | + | 2 | 1,761 to 9,873 | 17,359 to 25,093 | 30,124 | `28M6D3M15D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 1 | 1,768 to 9,925 | 14,035 to 18,028 | 26,170 | `60D` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 1,830 to 7,048 | 19,571 to 24,764 | 30,124 | `60D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 1,889 to 4,636 | 3,117 to 5,914 | 22,829 | `6M21D10M1D22M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 2 | 2,087 to 6,591 | 18,855 to 23,251 | 30,124 | `6M7D3M14D30M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 3 | 2,147 to 8,751 | 8,115 to 14,728 | 26,170 | `49D3M1I8M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 2,258 to 5,268 | 110 to 3,085 | 22,829 | `49D3M1I8M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 2,378 to 7,191 | 20,157 to 24,907 | 30,124 | `30D30M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 2,540 to 8,673 | 16,911 to 22,897 | 29,266 | `16M8D3M13D20M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 2,552 to 7,113 | 3,310 to 7,723 | 22,829 | `26M21D13M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 2,664 to 6,768 | 10,800 to 14,836 | 26,170 | `3M9D3M10D1M1D33M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 2,777 to 7,938 | 12,903 to 17,917 | 26,170 | `6M21D25M8D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 6 | 2,786 to 9,857 | 15 to 7,152 | 22,829 | `6M21D30M1D2M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 2,861 to 8,053 | 3,075 to 7,727 | 22,829 | `60D` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 2 | 2,867 to 9,343 | 9,631 to 15,840 | 26,170 | `16M8D3M13D20M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 2 | 2,946 to 9,925 | 10,959 to 17,943 | 26,170 | `6M21D27M1D5M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 4 | 3,002 to 9,925 | 17,157 to 24,247 | 30,124 | `16M8D3M13D20M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,023 to 5,449 | 18,835 to 21,243 | 29,266 | `49D3M1I8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 3,047 to 5,118 | 13,922 to 15,972 | 26,170 | `16M1D13M18D1M3D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,115 to 6,234 | 19,552 to 22,604 | 29,266 | `12M48D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,170 to 5,410 | 3,072 to 5,014 | 22,829 | `16M1D2M21D20M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,184 to 6,177 | 18,528 to 21,263 | 29,266 | `32D2M1D25M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 3,275 to 5,966 | 12,763 to 15,433 | 26,170 | `30M1D1M21D7M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 3,448 to 7,659 | 3,659 to 7,723 | 22,829 | `26M34D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 3,510 to 9,921 | 927 to 6,747 | 22,829 | `30D27M1D2M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,543 to 7,542 | 16,939 to 20,367 | 29,266 | `31D29M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,568 to 5,640 | 15,369 to 17,301 | 29,266 | `35D25M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,653 to 7,266 | 140 to 3,476 | 22,829 | `13M1D14M6D3M15D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 1 | 3,764 to 5,352 | 15,675 to 17,120 | 26,170 | `31D29M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 5 | 3,811 to 9,925 | 1 to 6,243 | 22,829 | `1D15M8D3M13D20M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,824 to 6,857 | 4,348 to 7,350 | 22,829 | `12M1D15M6D3M15D8M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,935 to 9,278 | 16,339 to 21,573 | 30,124 | `4M3D3M4D2M10D3M3D28M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,941 to 8,069 | 3 to 3,810 | 22,829 | `25M35D` |
| `SRR10238607.792775` | `other` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 2 | 4,105 to 4,574 | 17,797 to 18,205 | 18,205 | `6M21D33M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 4,130 to 8,185 | 1,199 to 5,209 | 22,829 | `6M7D3M11D1M2D30M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 1 | 4,182 to 8,705 | 10,152 to 14,836 | 26,170 | `16M1D11M6D3M15D8M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `2M7D2M10D3M3D25M1D7M` (2 rows), `2M7D2M10D3M3D22M1I11M` (1 row); `possible_shift`: `6M1I24M1D5M21D3M` (1 row); `crossed`: `19M21D20M` (83 rows), `28M6D3M15D8M` (50 rows), `1D4M55D` (22 rows), `53D7M` (15 rows), `16M8D3M13D20M` (8 rows), `26M21D13M` (7 rows), `1D15M8D3M13D20M` (5 rows), `49D3M1I8M` (5 rows), `60D` (5 rows), `12M48D` (3 rows), `26M34D` (2 rows), `31D29M` (2 rows), `10M21D29M` (1 row), `12M1D15M6D3M15D8M` (1 row), `13M1D14M6D3M15D8M` (1 row), `16M1D11M6D3M15D8M` (1 row), `16M1D2M21D20M` (1 row), `19M41D` (1 row), `25M35D` (1 row), `32D28M` (1 row), `32D2M1D25M` (1 row), `35D25M` (1 row), `4M3D3M4D2M10D3M3D28M` (1 row); `other`: `6M21D33M` (91 rows), `30M18D1M3D8M` (32 rows), `30M1D3M21D5M` (17 rows), `6M7D3M14D30M` (17 rows), `30M1D1M21D7M` (13 rows), `6M21D30M1D2M` (6 rows), `27D33M` (5 rows), `6M7D3M14D4M1D25M` (3 rows), `6M21D27M1D5M` (2 rows), `16M1D13M18D1M3D8M` (1 row), `1D5M7D3M14D30M` (1 row), `30D27M1D2M` (1 row), `30D30M` (1 row), `3M9D3M10D1M1D33M` (1 row), `5M2D3M4D2M14D30M` (1 row), `6M21D10M1D22M` (1 row), `6M21D25M8D` (1 row), `6M7D3M11D1M2D30M` (1 row); `left_out`: `28M6D3M15D8M` (12 rows), `6M21D33M` (8 rows), `30M18D1M3D8M` (2 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.310664` | 0 | 8906 | `NC_004354.4` | 14,270,066 to 14,295,997 | - | 1 to 26,170 | 26,170 | 60 | primary |
| `SRR10238607.513667` | 0 | 8881 | `NC_004354.4` | 14,263,169 to 14,292,215 | + | 1 to 29,266 | 29,266 | 60 | primary |
| `SRR10238607.792775` | 0 | 9007 | `NC_004354.4` | 14,287,537 to 14,311,722 | - | 1 to 18,201 | 18,205 | 60 | primary |
| `SRR10238607.848034` | 0 | 8975 | `NC_004354.4` | 14,280,116 to 14,303,033 | + | 1 to 22,829 | 22,829 | 60 | primary |
| `SRR10238607.975682` | 0 | 8874 | `NC_004354.4` | 14,262,121 to 14,292,298 | + | 1 to 30,124 | 30,124 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.848034` (`possible_shift`): 1 record on `NC_004354.4` +, read bases 1 to 22,829. **[ran]**
- `SRR10238607.513667` (`crossed`): 1 record on `NC_004354.4` +, read bases 1 to 29,266. **[ran]**
- `SRR10238607.792775` (`other`): 1 record on `NC_004354.4` -, read bases 1 to 18,201. **[ran]**
- `SRR10238607.975682` (`direct`): 1 record on `NC_004354.4` +, read bases 1 to 30,124. **[ran]**
- `SRR10238607.310664` (`direct`): 1 record on `NC_004354.4` -, read bases 1 to 26,170. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 2 direct examples have `12M48D`, `16M1D11M6D3M15D8M`, `16M1D13M18D1M3D8M`, `16M8D3M13D20M`, `19M21D20M`, `1D4M55D`, `26M21D13M`, `27D33M`, `28M6D3M15D8M`, `2M7D2M10D3M3D22M1I11M`, `2M7D2M10D3M3D25M1D7M`, `30D30M`, `30M18D1M3D8M`, `30M1D1M21D7M`, `30M1D3M21D5M`, `31D29M`, `3M9D3M10D1M1D33M`, `49D3M1I8M`, `4M3D3M4D2M10D3M3D28M`, `5M2D3M4D2M14D30M`, `60D`, `6M21D25M8D`, `6M21D27M1D5M`, `6M21D33M`, `6M7D3M14D30M`, and those of the 3 others have `10M21D29M`, `12M1D15M6D3M15D8M`, `12M48D`, `13M1D14M6D3M15D8M`, `16M1D2M21D20M`, `16M8D3M13D20M`, `19M21D20M`, `19M41D`, `1D15M8D3M13D20M`, `1D4M55D`, `1D5M7D3M14D30M`, `25M35D`, `26M21D13M`, `26M34D`, `27D33M`, `28M6D3M15D8M`, `30D27M1D2M`, `30M18D1M3D8M`, `30M1D1M21D7M`, `31D29M`, `32D28M`, `32D2M1D25M`, `35D25M`, `49D3M1I8M`, `53D7M`, `60D`, `6M1I24M1D5M21D3M`, `6M21D10M1D22M`, `6M21D30M1D2M`, `6M21D33M`, `6M7D3M11D1M2D30M`, `6M7D3M14D30M`, `6M7D3M14D4M1D25M` (14 of these are in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: the same sets of values in both groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

**The joint failure, beside what the specification gives.** The specification gives, from run 012, 21 molecules that keep the call under `aligned_5`, 157 under `boundary_aligned`, and 4 direct ones. The summary of this run has 21 with five aligned bases on each side on a row, 157 with both boundary bases on a row, 17 with each on another row and both on none, and 4 direct: the first two numbers holds, and the number of direct ones holds. **[ran]**


## 9. Part L: the two targeted introns

**These two were chosen for what was already seen of them, and say nothing about how often anything happens.** **[read]** (the specification)

#### Line 480: `CG2033`, `NC_004354.4`, 13,337,540 to 13,337,602 (`targeted`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 166 | 166 | 1 | 1 | 164 | 1 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 166 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 4 | 0 | 5+ | 164 | 98.8% |
| `direct` | none | . | 0 | 0 | 5+ | 1 | 0.6% |
| `crossed` | both | D | 3 | 0 | 5+ | 1 | 0.6% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 4, 0 read bases inserted between the two bases, smaller flank 5+. It has 164 of the 166 molecules (98.8%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 166 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 4 | 0 | 5+ | `elsewhere` | 164 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 1 |
| `crossed` | both | D | 3 | 0 | 5+ | `elsewhere` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 1 |
| `possible_shift` | `another_contig` | 164 |
| `crossed` | `another_contig` | 1 |

**Each other site, by its relation** (`long/inspect.sites.tsv`). The offsets are the start and the end of the site less those of the drawn intron: **[ran]**

| Relation | Site start | Site end | Start offset | End offset | Molecules | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` | `shared_with_drawn` | `direct_at_both` | `direct_here_and_not_at_drawn` | Of those, without an inserted base | Of those, by a mate with a row at the drawn intron |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `context` | 13,336,380 | 13,337,504 | -1160 | -98 | 166 | 166 | 166 | 0 | 0 | 0 | 0 | 166 | 1 | 165 | 165 | 165 |
| `candidate` | 13,337,540 | 13,337,606 | 0 | 4 | 166 | 166 | 166 | 0 | 0 | 0 | 0 | 166 | 1 | 165 | 165 | 165 |
| `candidate` | 13,337,540 | 13,337,610 | 0 | 8 | 166 | 166 | 1 | 0 | 0 | 0 | 0 | 166 | 1 | 165 | 1 | 165 |

The site at 13,336,380 to 13,337,504 is **context**: a neighbor, and no other boundary for the drawn intron. It ends before the drawn intron begins, with 35 bases between the two. A molecule that the two share says nothing about the drawn boundary. **[ran]**

**The distinct molecules** (`long/inspect.candidates.tsv`): of the 166 molecules of the drawn intron, 165 are not direct there. Of those, 165 also meet the direct criterion at a candidate, 165 at a candidate without an inserted base, 165 at more than one candidate, and 0 at a context site and no candidate. **[ran]**

**165 molecules are direct at two candidates: a tie.** The script does not break it, and neither does this report. No site is chosen for them. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 166 molecules, 166 have five aligned bases on each side on a row that counts, 1 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 1 `direct`, 3 `possible_shift`, 1 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2313930 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | + | 100 to 723 | 8,302 to 8,909 | 22,586 | 8301, 13677 | `60M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2313970 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | + | 100 to 723 | 592 to 1,199 | 25,056 | 591, 23857 | `60M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2313997 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | - | 100 to 723 | 17,323 to 17,931 | 25,849 | 7918, 17322 | `60M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2314071 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | - | 101 to 723 | 1,021 to 1,628 | 24,704 | 23076, 1020 | `22M1D37M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2314072 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | + | 105 to 723 | 9,349 to 9,951 | 20,043 | 9348, 10092 | `4M1D55M` |
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2314645 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | + | 75 to 719 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `60M` |
| `SRR10238607.263347` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 2314645 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | + | 75 to 719 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `21M4I30M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2314671 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | + | 75 to 719 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `3M1I2M4I55M` |
| `SRR10238607.571656` | `crossed` | candidate, 13,337,540 to 13,337,610 | 2314671 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | + | 75 to 719 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `21M4I3M3I5M1I2M4I20M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2314686 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | + | 75 to 719 | 567 to 1,199 | 25,056 | 566, 23857 | `60M` |
| `SRR10238607.712365` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 2314686 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | + | 75 to 719 | 567 to 1,199 | 25,056 | 566, 23857 | `21M4I30M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2314713 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | - | 75 to 719 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `60M` |
| `SRR10238607.72187` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 2314713 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | - | 75 to 719 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `21M4I30M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2314757 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | - | 75 to 719 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `22M1D37M` |
| `SRR10238607.786856` | `direct` | candidate, 13,337,540 to 13,337,610 | 2314757 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | - | 75 to 719 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `21M4I1M1I26M1D2M` |
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315194 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | + | 8 to 656 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `60M` |
| `SRR10238607.263347` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 2315194 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | + | 8 to 656 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `55M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2315220 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | + | 8 to 656 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `3M1I2M4I55M` |
| `SRR10238607.571656` | `crossed` | candidate, 13,337,540 to 13,337,606 | 2315220 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | + | 8 to 656 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `28M3I5M1I2M4I20M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315235 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | + | 8 to 656 | 567 to 1,199 | 25,056 | 566, 23857 | `60M` |
| `SRR10238607.712365` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 2315235 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | + | 8 to 656 | 567 to 1,199 | 25,056 | 566, 23857 | `55M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315262 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | - | 8 to 656 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `60M` |
| `SRR10238607.72187` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 2315262 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | - | 8 to 656 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `55M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2315306 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | - | 8 to 656 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `22M1D37M` |
| `SRR10238607.786856` | `direct` | candidate, 13,337,540 to 13,337,606 | 2315306 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | - | 8 to 656 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `26M1I26M1D2M` |
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315750 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | + | 8 to 660 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `60M` |
| `SRR10238607.263347` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 2315750 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `possible_shift` | + | 8 to 660 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `25M4D30M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2315776 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | + | 8 to 660 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `3M1I2M4I55M` |
| `SRR10238607.571656` | `crossed` | drawn, 13,337,540 to 13,337,602 | 2315776 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `crossed` | + | 8 to 660 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `25M2I2M3D7M1I2M4I20M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315791 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | + | 8 to 660 | 567 to 1,199 | 25,056 | 566, 23857 | `60M` |
| `SRR10238607.712365` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 2315791 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `possible_shift` | + | 8 to 660 | 567 to 1,199 | 25,056 | 566, 23857 | `25M4D30M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315818 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | - | 8 to 660 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `60M` |
| `SRR10238607.72187` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 2315818 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `possible_shift` | - | 8 to 660 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `25M4D30M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2315862 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | - | 8 to 660 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `22M1D37M` |
| `SRR10238607.786856` | `direct` | drawn, 13,337,540 to 13,337,602 | 2315862 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `direct` | - | 8 to 660 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `24M3D29M1D2M` |
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2316464 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | + | 100 to 723 | 8,302 to 8,909 | 22,586 | 8301, 13677 | `60M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2316504 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | + | 100 to 723 | 592 to 1,199 | 25,056 | 591, 23857 | `60M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2316531 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | - | 100 to 723 | 17,323 to 17,931 | 25,849 | 7918, 17322 | `60M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2316605 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | - | 101 to 723 | 1,021 to 1,628 | 24,704 | 23076, 1020 | `22M1D37M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2316606 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | + | 105 to 723 | 9,349 to 9,951 | 20,043 | 9348, 10092 | `4M1D55M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `24M3D29M1D2M` (1 row); `possible_shift`: `25M4D30M` (3 rows); `crossed`: `25M2I2M3D7M1I2M4I20M` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.263347` | 0 | 38826 | `NT_033778.4` | 10,813,471 to 10,836,068 | + | 1 to 22,586 | 22,586 | 60 | primary |
| `SRR10238607.571656` | 0 | 38824 | `NT_033778.4` | 10,812,431 to 10,832,476 | + | 1 to 20,043 | 20,043 | 60 | primary |
| `SRR10238607.712365` | 0 | 38874 | `NT_033778.4` | 10,821,185 to 10,846,244 | + | 1 to 25,056 | 25,056 | 60 | primary |
| `SRR10238607.72187` | 0 | 38829 | `NT_033778.4` | 10,813,856 to 10,839,694 | - | 1 to 25,849 | 25,849 | 60 | primary |
| `SRR10238607.786856` | 0 | 38730 | `NT_033778.4` | 10,798,676 to 10,823,402 | - | 1 to 24,704 | 24,704 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.712365` (`possible_shift`): 1 record on `NT_033778.4` +, read bases 1 to 25,056. **[ran]**
- `SRR10238607.571656` (`crossed`): 1 record on `NT_033778.4` +, read bases 1 to 20,043. **[ran]**
- `SRR10238607.786856` (`direct`): 1 record on `NT_033778.4` -, read bases 1 to 24,704. **[ran]**
- `SRR10238607.263347` (`possible_shift`): 1 record on `NT_033778.4` +, read bases 1 to 22,586. **[ran]**
- `SRR10238607.72187` (`possible_shift`): 1 record on `NT_033778.4` -, read bases 1 to 25,849. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 1 direct example have `24M3D29M1D2M`, and those of the 4 others have `25M2I2M3D7M1I2M4I20M`, `25M4D30M` (none in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

#### Line 533: `CG3019`, `NC_004354.4`, 1,033,408 to 1,040,986 (`targeted`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 142 | 142 | 0 | 0 | 142 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 142 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | 142 | 100.0% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+. It has 142 of the 142 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 284 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | `parent_without_intron` | 276 |
| `possible_shift` | before | . | 1 | 0 | 5+ | `not_aligned` | 8 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `gene_contig` | 138 |
| `possible_shift` | `unplaced` | 4 |

**Each other site, by its relation** (`long/inspect.sites.tsv`). The offsets are the start and the end of the site less those of the drawn intron: **[ran]**

| Relation | Site start | Site end | Start offset | End offset | Molecules | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` | `shared_with_drawn` | `direct_at_both` | `direct_here_and_not_at_drawn` | Of those, without an inserted base | Of those, by a mate with a row at the drawn intron |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `candidate` | 1,033,402 | 1,040,981 | -6 | -5 | 77 | 77 | 77 | 0 | 0 | 0 | 0 | 77 | 0 | 77 | 77 | 77 |

**The distinct molecules** (`long/inspect.candidates.tsv`): of the 142 molecules of the drawn intron, 142 are not direct there. Of those, 77 also meet the direct criterion at a candidate, 77 at a candidate without an inserted base, 0 at more than one candidate, and 0 at a context site and no candidate. **[ran]**

No molecule that is not direct at the drawn intron is direct at more than one candidate: there is no tie. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 142 molecules, 142 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.325773` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86874 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | + | 1 to 4,836 | 4,246 to 9,371 | 23,980 | 4245, 14609 | `29M1D30M` |
| `SRR10238607.547226` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86891 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | + | 1 to 4,836 | 2,239 to 7,375 | 31,200 | 2238, 23825 | `29M1D30M` |
| `SRR10238607.493507` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86960 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | - | 1 to 1,607 | 1 to 1,602 | 24,418 | 22816, 0 | `29M1D30M` |
| `SRR10238607.918648` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86983 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | - | 1 to 4,836 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `29M1D30M` |
| `SRR10238607.1055281` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86997 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | - | 1 to 4,836 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `29M1D30M` |
| `SRR10238607.325773` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87043 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | + | 1 to 4,056 | 4,246 to 9,371 | 23,980 | 4245, 14609 | `29M1D30M` |
| `SRR10238607.547226` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87060 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | + | 1 to 4,056 | 2,239 to 7,375 | 31,200 | 2238, 23825 | `29M1D30M` |
| `SRR10238607.493507` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87129 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | - | 1 to 1,538 | 70 to 1,602 | 24,418 | 22816, 69 | `29M1D30M` |
| `SRR10238607.918648` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87152 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | - | 1 to 4,056 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `29M1D30M` |
| `SRR10238607.1055281` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87166 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | - | 1 to 4,056 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `29M1D30M` |
| `SRR10238607.493507` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87250 | 0 | `lcl|NC_004354.4_mrna_NM_001272187.2_283` | 1 | `direct` | - | 1 to 508 | 1,095 to 1,602 | 24,418 | 22816, 1094 | `60M` |
| `SRR10238607.918648` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87265 | 0 | `lcl|NC_004354.4_mrna_NM_001272187.2_283` | 1 | `direct` | - | 1 to 3,355 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `60M` |
| `SRR10238607.1055281` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87270 | 0 | `lcl|NC_004354.4_mrna_NM_001272187.2_283` | 1 | `direct` | - | 1 to 3,355 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `60M` |
| `SRR10238607.493507` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87421 | 0 | `lcl|NC_004354.4_mrna_NM_001258529.2_284` | 1 | `direct` | - | 1 to 508 | 1,095 to 1,602 | 24,418 | 22816, 1094 | `60M` |
| `SRR10238607.918648` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87436 | 0 | `lcl|NC_004354.4_mrna_NM_001258529.2_284` | 1 | `direct` | - | 1 to 3,609 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `60M` |
| `SRR10238607.1055281` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87441 | 0 | `lcl|NC_004354.4_mrna_NM_001258529.2_284` | 1 | `direct` | - | 1 to 3,609 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `60M` |
| `SRR10238607.493507` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87593 | 0 | `lcl|NC_004354.4_mrna_NM_001258528.2_285` | 1 | `direct` | - | 1 to 508 | 1,095 to 1,602 | 24,418 | 22816, 1094 | `60M` |
| `SRR10238607.918648` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87608 | 0 | `lcl|NC_004354.4_mrna_NM_001258528.2_285` | 1 | `direct` | - | 1 to 3,478 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `60M` |
| `SRR10238607.1055281` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87613 | 0 | `lcl|NC_004354.4_mrna_NM_001258528.2_285` | 1 | `direct` | - | 1 to 3,478 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `60M` |
| `SRR10238607.493507` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87766 | 0 | `lcl|NC_004354.4_mrna_NM_057408.6_286` | 1 | `direct` | - | 1 to 508 | 1,095 to 1,602 | 24,418 | 22816, 1094 | `60M` |
| `SRR10238607.918648` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87782 | 0 | `lcl|NC_004354.4_mrna_NM_057408.6_286` | 1 | `direct` | - | 1 to 3,199 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `60M` |
| `SRR10238607.1055281` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87787 | 0 | `lcl|NC_004354.4_mrna_NM_057408.6_286` | 1 | `direct` | - | 1 to 3,199 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `60M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `29M1D30M` (10 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.1055281` | 0 | 1822 | `NC_004354.4` | 1,023,269 to 1,054,046 | - | 2 to 23,181 | 23,181 | 60 | primary |
| `SRR10238607.325773` | 0 | 1851 | `NC_004354.4` | 1,029,059 to 1,060,671 | + | 1 to 23,980 | 23,980 | 60 | primary |
| `SRR10238607.493507` | 0 | 1738 | `NC_004354.4` | 1,010,498 to 1,042,501 | - | 1 to 24,412 | 24,418 | 60 | primary |
| `SRR10238607.547226` | 0 | 1856 | `NC_004354.4` | 1,031,073 to 1,078,590 | + | 1 to 31,200 | 31,200 | 60 | primary |
| `SRR10238607.918648` | 0 | 1797 | `NC_004354.4` | 1,019,954 to 1,054,077 | - | 1 to 26,522 | 26,522 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.1055281` (`possible_shift`): 1 record on `NC_004354.4` -, read bases 2 to 23,181. **[ran]**
- `SRR10238607.547226` (`possible_shift`): 1 record on `NC_004354.4` +, read bases 1 to 31,200. **[ran]**
- `SRR10238607.493507` (`possible_shift`): 1 record on `NC_004354.4` -, read bases 1 to 24,412. **[ran]**
- `SRR10238607.325773` (`possible_shift`): 1 record on `NC_004354.4` +, read bases 1 to 23,980. **[ran]**
- `SRR10238607.918648` (`possible_shift`): 1 record on `NC_004354.4` -, read bases 1 to 26,522. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**


A molecule that is not direct at the drawn intron and also meets the direct criterion at a candidate has a record that meets the direct criterion at that other annotated junction. That says nothing about where the molecule came from, and nothing yet about a copy. **[read]** (the specification)

## 10. Step C, part S: the three introns that are also lost on the pairs of ISO1

One intron of the draw (`CG40196`) and the two targeted ones. A molecule is a pair here, and either mate can give its class. **The tables of this step are of the rows of run 010,** the baseline that run 012 counted, and not of the rows of run 013. **[read]** (the specification)

Step C printed (`provenance/run-logs/C.molecules.txt` and `C.records.txt`): **[ran]**

```
3 drawn introns, 7 sites, 2 drawn introns with a candidate, 1 with a context site
118 transcript records and 42 genome records of 15 molecules
```

Neither command stopped: the script's own counts at each of the 7 sites of the pairs are those of run 012, and every record of the examples was the one that they name. `--shared-only` took 3 lines of the draw: line 842 (`CG40196`, `draw`), line 480 (`CG2033`, `targeted`), line 533 (`CG3019`, `targeted`). **[ran]**

**What is known beforehand, from the committed tables,** statement by statement: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| 7 sites in all, 2 drawn introns with a candidate, and 1 with a context site | 7, 2, and 1 | holds |
| `CG40196`: 120, 0, and 120 molecules that count, direct ones, and shifted ones | 120, 0, and 120 | holds |
| `CG2033`: 58, 1, and 57 molecules that count, direct ones, and shifted ones | 58, 1, and 57 | holds |
| `CG3019`: 46, 0, and 46 molecules that count, direct ones, and shifted ones | 46, 0, and 46 | holds |
| The two candidates of `CG2033` have 59 and 38 molecules that count and its context site has 56, all of them direct | 59 (59 direct), 38 (38 direct), and 56 (56 direct) | holds |
| Without an inserted base, the direct molecules are 59 of the 59 at the candidate 4 bases on and 1 of the 38 at the one 8 bases on | 59 of 59, and 1 of 38 | holds |
| The candidate of `CG3019` has 46, all direct | candidate: 46 that count, 46 direct | holds |


#### Line 842: `CG40196`, `NT_033778.4`, 1,516,662 to 1,521,331 (`draw`, `boundary`), the pairs of ISO1

**The molecules by class** (`short/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 120 | 120 | 0 | 0 | 120 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`short/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 120 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 5 | 0 | 5+ | 120 | 100.0% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 5, 0 read bases inserted between the two bases, smaller flank 5+. It has 120 of the 120 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`short/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 656 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 5 | 0 | 5+ | `parent_without_intron` | 516 |
| `possible_shift` | before | . | 5 | 0 | 5+ | `not_aligned` | 140 |

**Where the two read bases lie, by molecule** (`short/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `gene_contig` | 86 |
| `possible_shift` | `unplaced` | 23 |
| `possible_shift` | `conflicting` | 11 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`short/inspect.summary.json`): of the 120 molecules, 120 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`short/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`short/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`short/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435547 | 1 | `NM_001015167.3` | 2 | `possible_shift` | + | 206 to 360 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435548 | 1 | `NM_001015168.4` | 1 | `possible_shift` | + | 336 to 490 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435549 | 1 | `NM_001110544.3` | 2 | `possible_shift` | + | 318 to 472 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435550 | 1 | `NM_001170411.1` | 2 | `possible_shift` | + | 153 to 307 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435552 | 2 | `NM_001015167.3` | 2 | `possible_shift` | - | 219 to 369 | 5 to 150 | 150 | 0, 4 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435553 | 2 | `NM_001170411.1` | 2 | `possible_shift` | - | 166 to 316 | 5 to 150 | 150 | 0, 4 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435554 | 2 | `NM_001110544.3` | 2 | `possible_shift` | - | 331 to 481 | 5 to 150 | 150 | 0, 4 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435555 | 2 | `NM_001015168.4` | 1 | `possible_shift` | - | 349 to 499 | 5 to 150 | 150 | 0, 4 | `25M5D30M` |
| `SRR10728584.19739253` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 42030322 | 2 | `NM_001170411.1` | 2 | `possible_shift` | + | 154 to 308 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.19739253` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 42030323 | 2 | `NM_001015167.3` | 2 | `possible_shift` | + | 207 to 361 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.19739253` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 42030324 | 2 | `NM_001015168.4` | 1 | `possible_shift` | + | 337 to 491 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.19739253` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 42030325 | 2 | `NM_001110544.3` | 2 | `possible_shift` | + | 319 to 473 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478726 | 1 | `NM_001170411.1` | 2 | `possible_shift` | + | 171 to 313 | 1 to 138 | 150 | 0, 12 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478727 | 1 | `NM_001110544.3` | 2 | `possible_shift` | + | 336 to 478 | 1 to 138 | 150 | 0, 12 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478728 | 1 | `NM_001015168.4` | 1 | `possible_shift` | + | 354 to 496 | 1 to 138 | 150 | 0, 12 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478729 | 1 | `NM_001015167.3` | 2 | `possible_shift` | + | 224 to 366 | 1 to 138 | 150 | 0, 12 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478731 | 2 | `NM_001015168.4` | 1 | `possible_shift` | - | 354 to 496 | 1 to 138 | 150 | 12, 0 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478732 | 2 | `NM_001110544.3` | 2 | `possible_shift` | - | 336 to 478 | 1 to 138 | 150 | 12, 0 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478733 | 2 | `NM_001170411.1` | 2 | `possible_shift` | - | 171 to 313 | 1 to 138 | 150 | 12, 0 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478734 | 2 | `NM_001015167.3` | 2 | `possible_shift` | - | 224 to 366 | 1 to 138 | 150 | 12, 0 | `25M5D30M` |
| `SRR10728584.38624751` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 82172836 | 1 | `NM_001170411.1` | 2 | `possible_shift` | - | 157 to 311 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.38624751` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 82172837 | 1 | `NM_001110544.3` | 2 | `possible_shift` | - | 322 to 476 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.38624751` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 82172838 | 1 | `NM_001015168.4` | 1 | `possible_shift` | - | 340 to 494 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.38624751` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 82172839 | 1 | `NM_001015167.3` | 2 | `possible_shift` | - | 210 to 364 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616421 | 1 | `NM_001015168.4` | 1 | `possible_shift` | + | 377 to 531 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616422 | 1 | `NM_001110544.3` | 2 | `possible_shift` | + | 359 to 513 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616423 | 1 | `NM_001015167.3` | 2 | `possible_shift` | + | 247 to 401 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616424 | 1 | `NM_001170411.1` | 2 | `possible_shift` | + | 194 to 348 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616426 | 2 | `NM_001110544.3` | 2 | `possible_shift` | - | 397 to 551 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616427 | 2 | `NM_001170411.1` | 2 | `possible_shift` | - | 232 to 386 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616428 | 2 | `NM_001015167.3` | 2 | `possible_shift` | - | 285 to 439 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616429 | 2 | `NM_001015168.4` | 1 | `possible_shift` | - | 415 to 569 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `25M5D30M` (32 rows). **[ran]**

Every genome record of the examples (`short/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10728584.12899135` | 1 | 33524 | `NT_033778.4` | 1,521,333 to 1,521,445 | - | 1 to 113 | 150 | 60 | primary |
| `SRR10728584.12899135` | 1 | 33525 | `NT_033778.4` | 1,516,621 to 1,516,662 | - | 109 to 150 | 150 | 60 | supplementary |
| `SRR10728584.12899135` | 2 | 33526 | `NT_033778.4` | 1,521,333 to 1,521,432 | + | 51 to 150 | 150 | 60 | primary |
| `SRR10728584.12899135` | 2 | 33527 | `NT_033778.4` | 1,516,612 to 1,516,662 | + | 5 to 55 | 150 | 60 | supplementary |
| `SRR10728584.19739253` | 1 | 51272 | `NT_033778.4` | 1,516,514 to 1,516,663 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.19739253` | 2 | 51273 | `NT_033778.4` | 1,521,333 to 1,521,444 | - | 1 to 112 | 150 | 60 | primary |
| `SRR10728584.19739253` | 2 | 51274 | `NT_033778.4` | 1,516,620 to 1,516,662 | - | 108 to 150 | 150 | 60 | supplementary |
| `SRR10728584.22787468` | 1 | 59245 | `NT_033778.4` | 1,521,333 to 1,521,427 | - | 1 to 95 | 150 | 60 | primary |
| `SRR10728584.22787468` | 1 | 59246 | `NT_033778.4` | 1,516,615 to 1,516,662 | - | 91 to 138 | 150 | 60 | supplementary |
| `SRR10728584.22787468` | 2 | 59247 | `NT_033778.4` | 1,521,333 to 1,521,427 | + | 44 to 138 | 150 | 60 | primary |
| `SRR10728584.22787468` | 2 | 59248 | `NT_033778.4` | 1,516,615 to 1,516,662 | + | 1 to 48 | 150 | 60 | supplementary |
| `SRR10728584.38624751` | 1 | 100892 | `NT_033778.4` | 1,521,333 to 1,521,441 | + | 42 to 150 | 150 | 60 | primary |
| `SRR10728584.38624751` | 1 | 100893 | `NT_033778.4` | 1,516,617 to 1,516,662 | + | 1 to 46 | 150 | 60 | supplementary |
| `SRR10728584.38624751` | 2 | 100894 | `NT_033778.4` | 1,521,333 to 1,521,478 | - | 1 to 146 | 150 | 60 | primary |
| `SRR10728584.39770036` | 1 | 103871 | `NT_033778.4` | 1,516,580 to 1,516,662 | - | 68 to 150 | 150 | 60 | primary |
| `SRR10728584.39770036` | 1 | 103872 | `NT_033778.4` | 1,521,333 to 1,521,404 | - | 1 to 72 | 150 | 60 | supplementary |
| `SRR10728584.39770036` | 2 | 103873 | `NT_033778.4` | 1,516,542 to 1,516,662 | + | 1 to 121 | 150 | 60 | primary |
| `SRR10728584.39770036` | 2 | 103874 | `NT_033778.4` | 1,521,333 to 1,521,366 | + | 117 to 150 | 150 | 60 | supplementary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10728584.12899135` (`possible_shift`): mate 1: 2 records on `NT_033778.4` -, read bases 1 to 113, 109 to 150; mate 2: 2 records on `NT_033778.4` +, read bases 51 to 150, 5 to 55. **[ran]**
- `SRR10728584.22787468` (`possible_shift`): mate 1: 2 records on `NT_033778.4` -, read bases 1 to 95, 91 to 138; mate 2: 2 records on `NT_033778.4` +, read bases 44 to 138, 1 to 48. **[ran]**
- `SRR10728584.39770036` (`possible_shift`): mate 1: 2 records on `NT_033778.4` -, read bases 68 to 150, 1 to 72; mate 2: 2 records on `NT_033778.4` +, read bases 1 to 121, 117 to 150. **[ran]**
- `SRR10728584.38624751` (`possible_shift`): mate 1: 2 records on `NT_033778.4` +, read bases 42 to 150, 1 to 46; mate 2: 1 record on `NT_033778.4` -, read bases 1 to 146. **[ran]**
- `SRR10728584.19739253` (`possible_shift`): mate 1: 1 record on `NT_033778.4` +, read bases 1 to 150; mate 2: 2 records on `NT_033778.4` -, read bases 1 to 112, 108 to 150. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

**Beside itself in part L,** line 842. On the long reads the pattern with the most molecules is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 5, 0 read bases inserted between the two bases, smaller flank 5+, with 373 of 376 molecules (99.2%). On the pairs of ISO1 it is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 5, 0 read bases inserted between the two bases, smaller flank 5+, with 120 of 120 molecules (100.0%). **The same pattern in both samples.** **[ran]** The two samples have no molecule in common, and no molecule of one is set beside a molecule of the other. **[read]** (the specification)

#### Line 480: `CG2033`, `NC_004354.4`, 13,337,540 to 13,337,602 (`targeted`, `boundary`), the pairs of ISO1

**The molecules by class** (`short/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 58 | 58 | 1 | 1 | 57 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`short/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 58 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 4 | 0 | 5+ | 57 | 98.3% |
| `direct` | none | . | 0 | 0 | 5+ | 1 | 1.7% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 4, 0 read bases inserted between the two bases, smaller flank 5+. It has 57 of the 58 molecules (98.3%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`short/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 84 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 4 | 0 | 5+ | `elsewhere` | 80 |
| `possible_shift` | before | . | 4 | 0 | 5+ | `not_aligned` | 3 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 1 |

**Where the two read bases lie, by molecule** (`short/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 1 |
| `possible_shift` | `another_contig` | 54 |
| `possible_shift` | `conflicting` | 3 |

**Each other site, by its relation** (`short/inspect.sites.tsv`). The offsets are the start and the end of the site less those of the drawn intron: **[ran]**

| Relation | Site start | Site end | Start offset | End offset | Molecules | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` | `shared_with_drawn` | `direct_at_both` | `direct_here_and_not_at_drawn` | Of those, without an inserted base | Of those, by a mate with a row at the drawn intron |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `context` | 13,336,380 | 13,337,504 | -1160 | -98 | 56 | 56 | 56 | 0 | 0 | 0 | 0 | 48 | 1 | 47 | 47 | 45 |
| `candidate` | 13,337,540 | 13,337,606 | 0 | 4 | 59 | 59 | 59 | 0 | 0 | 0 | 0 | 58 | 1 | 57 | 57 | 57 |
| `candidate` | 13,337,540 | 13,337,610 | 0 | 8 | 38 | 38 | 1 | 0 | 0 | 0 | 0 | 38 | 0 | 38 | 1 | 38 |

The site at 13,336,380 to 13,337,504 is **context**: a neighbor, and no other boundary for the drawn intron. It ends before the drawn intron begins, with 35 bases between the two. A molecule that the two share says nothing about the drawn boundary. **[ran]**

**The distinct molecules** (`short/inspect.candidates.tsv`): of the 58 molecules of the drawn intron, 57 are not direct there. Of those, 57 also meet the direct criterion at a candidate, 57 at a candidate without an inserted base, 38 at more than one candidate, and 0 at a context site and no candidate. **[ran]**

**38 molecules are direct at two candidates: a tie.** The script does not break it, and neither does this report. No site is chosen for them. **[ran]**

**The two halves of the condition** (`short/inspect.summary.json`): of the 58 molecules, 58 have five aligned bases on each side on a row that counts, 1 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`short/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`short/inspect.examples.tsv`): 5 molecules, chosen by the script: 1 `direct`, 4 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`short/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551570 | 1 | `NM_001169267.2` | 2 | `direct` | + | 8 to 145 | 8 to 145 | 150 | 7, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 26551570 | 1 | `NM_001169267.2` | 1 | `direct` | + | 8 to 145 | 8 to 145 | 150 | 7, 5 | `55M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551571 | 1 | `NM_167360.3` | 2 | `direct` | + | 8 to 149 | 8 to 145 | 150 | 7, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 26551571 | 1 | `NM_167360.3` | 1 | `possible_shift` | + | 8 to 149 | 8 to 145 | 150 | 7, 5 | `25M4D30M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551572 | 1 | `NM_167362.3` | 2 | `direct` | + | 75 to 208 | 8 to 145 | 150 | 7, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 26551572 | 1 | `NM_167362.3` | 1 | `direct` | + | 75 to 208 | 8 to 145 | 150 | 7, 5 | `21M4I30M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551573 | 1 | `NM_079970.6` | 1 | `direct` | + | 100 to 212 | 33 to 145 | 150 | 32, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551574 | 1 | `NM_167363.3` | 1 | `direct` | + | 100 to 212 | 33 to 145 | 150 | 32, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551575 | 2 | `NM_001169267.2` | 2 | `direct` | - | 8 to 147 | 1 to 140 | 150 | 10, 0 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 26551575 | 2 | `NM_001169267.2` | 1 | `direct` | - | 8 to 147 | 1 to 140 | 150 | 10, 0 | `55M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551576 | 2 | `NM_167360.3` | 2 | `direct` | - | 8 to 151 | 1 to 140 | 150 | 10, 0 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 26551576 | 2 | `NM_167360.3` | 1 | `possible_shift` | - | 8 to 151 | 1 to 140 | 150 | 10, 0 | `25M4D30M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551577 | 2 | `NM_167362.3` | 2 | `direct` | - | 75 to 210 | 1 to 140 | 150 | 10, 0 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 26551577 | 2 | `NM_167362.3` | 1 | `direct` | - | 75 to 210 | 1 to 140 | 150 | 10, 0 | `21M4I30M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551578 | 2 | `NM_167363.3` | 1 | `direct` | - | 100 to 214 | 1 to 115 | 150 | 35, 0 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551579 | 2 | `NM_079970.6` | 1 | `direct` | - | 100 to 214 | 1 to 115 | 150 | 35, 0 | `60M` |
| `SRR10728584.17754091` | `possible_shift` | context, 13,336,380 to 13,337,504 | 37816616 | 2 | `NM_001169267.2` | 2 | `direct` | - | 8 to 81 | 1 to 74 | 150 | 76, 0 | `44M` |
| `SRR10728584.17754091` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 37816616 | 2 | `NM_001169267.2` | 1 | `direct` | - | 8 to 81 | 1 to 74 | 150 | 76, 0 | `55M` |
| `SRR10728584.17754091` | `possible_shift` | context, 13,336,380 to 13,337,504 | 37816617 | 2 | `NM_167360.3` | 2 | `direct` | - | 8 to 85 | 1 to 74 | 150 | 76, 0 | `44M` |
| `SRR10728584.17754091` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 37816617 | 2 | `NM_167360.3` | 1 | `possible_shift` | - | 8 to 85 | 1 to 74 | 150 | 76, 0 | `25M4D30M` |
| `SRR10728584.22108334` | `possible_shift` | context, 13,336,380 to 13,337,504 | 47038721 | 1 | `NM_001169267.2` | 2 | `direct` | - | 8 to 84 | 1 to 77 | 150 | 73, 0 | `47M` |
| `SRR10728584.22108334` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 47038721 | 1 | `NM_001169267.2` | 1 | `direct` | - | 8 to 84 | 1 to 77 | 150 | 73, 0 | `55M` |
| `SRR10728584.22108334` | `possible_shift` | context, 13,336,380 to 13,337,504 | 47038722 | 1 | `NM_167360.3` | 2 | `direct` | - | 8 to 88 | 1 to 77 | 150 | 73, 0 | `47M` |
| `SRR10728584.22108334` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 47038722 | 1 | `NM_167360.3` | 1 | `possible_shift` | - | 8 to 88 | 1 to 77 | 150 | 73, 0 | `25M4D30M` |
| `SRR10728584.22108334` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 47038723 | 2 | `NM_001169267.2` | 1 | `direct` | + | 8 to 63 | 95 to 150 | 150 | 94, 0 | `55M` |
| `SRR10728584.22108334` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 47038724 | 2 | `NM_167360.3` | 1 | `possible_shift` | + | 8 to 67 | 95 to 150 | 150 | 94, 0 | `25M4D30M` |
| `SRR10728584.22109918` | `direct` | context, 13,336,380 to 13,337,504 | 47042340 | 1 | `NM_001169267.2` | 2 | `direct` | - | 8 to 84 | 1 to 77 | 150 | 73, 0 | `47M` |
| `SRR10728584.22109918` | `direct` | candidate, 13,337,540 to 13,337,606 | 47042340 | 1 | `NM_001169267.2` | 1 | `direct` | - | 8 to 84 | 1 to 77 | 150 | 73, 0 | `55M` |
| `SRR10728584.22109918` | `direct` | context, 13,336,380 to 13,337,504 | 47042341 | 1 | `NM_167360.3` | 2 | `direct` | - | 8 to 88 | 1 to 77 | 150 | 73, 0 | `47M` |
| `SRR10728584.22109918` | `direct` | drawn, 13,337,540 to 13,337,602 | 47042341 | 1 | `NM_167360.3` | 1 | `possible_shift` | - | 8 to 88 | 1 to 77 | 150 | 73, 0 | `25M4D30M` |
| `SRR10728584.22109918` | `direct` | candidate, 13,337,540 to 13,337,606 | 47042342 | 2 | `NM_001169267.2` | 1 | `direct` | + | 8 to 63 | 95 to 150 | 150 | 94, 0 | `55M` |
| `SRR10728584.22109918` | `direct` | drawn, 13,337,540 to 13,337,602 | 47042343 | 2 | `NM_167360.3` | 1 | `direct` | + | 8 to 67 | 95 to 150 | 150 | 94, 0 | `24M4D31M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940540 | 1 | `NM_001169267.2` | 2 | `direct` | + | 8 to 99 | 59 to 150 | 150 | 58, 0 | `60M` |
| `SRR10728584.30988496` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 65940540 | 1 | `NM_001169267.2` | 1 | `direct` | + | 8 to 99 | 59 to 150 | 150 | 58, 0 | `55M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940541 | 1 | `NM_167360.3` | 2 | `direct` | + | 8 to 103 | 59 to 150 | 150 | 58, 0 | `60M` |
| `SRR10728584.30988496` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 65940541 | 1 | `NM_167360.3` | 1 | `possible_shift` | + | 8 to 103 | 59 to 150 | 150 | 58, 0 | `25M4D30M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940542 | 1 | `NM_167362.3` | 2 | `direct` | + | 75 to 162 | 59 to 150 | 150 | 58, 0 | `60M` |
| `SRR10728584.30988496` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 65940542 | 1 | `NM_167362.3` | 1 | `direct` | + | 75 to 162 | 59 to 150 | 150 | 58, 0 | `21M4I30M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940543 | 1 | `NM_079970.6` | 1 | `direct` | + | 100 to 166 | 84 to 150 | 150 | 83, 0 | `60M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940544 | 1 | `NM_167363.3` | 1 | `direct` | + | 100 to 166 | 84 to 150 | 150 | 83, 0 | `60M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `24M4D31M` (1 row); `possible_shift`: `25M4D30M` (7 rows). **[ran]**

Every genome record of the examples (`short/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10728584.12485870` | 1 | 32463 | `NT_033778.4` | 10,821,744 to 10,821,888 | + | 1 to 145 | 150 | 60 | primary |
| `SRR10728584.12485870` | 2 | 32464 | `NT_033778.4` | 10,821,743 to 10,821,890 | - | 1 to 148 | 150 | 60 | primary |
| `SRR10728584.17754091` | 1 | 46130 | `NT_033778.4` | 10,821,633 to 10,821,782 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.17754091` | 2 | 46131 | `NT_033778.4` | 10,821,675 to 10,821,824 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.22108334` | 1 | 57473 | `NT_033778.4` | 10,821,678 to 10,821,827 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.22108334` | 2 | 57474 | `NT_033778.4` | 10,821,657 to 10,821,806 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.22109918` | 1 | 57483 | `NT_033778.4` | 10,821,678 to 10,821,827 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.22109918` | 2 | 57484 | `NT_033778.4` | 10,821,657 to 10,821,806 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.30988496` | 1 | 81272 | `NT_033778.4` | 10,821,693 to 10,821,842 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.30988496` | 2 | 81273 | `NT_033778.4` | 10,821,852 to 10,822,001 | - | 1 to 150 | 150 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10728584.12485870` (`possible_shift`): mate 1: 1 record on `NT_033778.4` +, read bases 1 to 145; mate 2: 1 record on `NT_033778.4` -, read bases 1 to 148. **[ran]**
- `SRR10728584.22109918` (`direct`): mate 1: 1 record on `NT_033778.4` -, read bases 1 to 150; mate 2: 1 record on `NT_033778.4` +, read bases 1 to 150. **[ran]**
- `SRR10728584.22108334` (`possible_shift`): mate 1: 1 record on `NT_033778.4` -, read bases 1 to 150; mate 2: 1 record on `NT_033778.4` +, read bases 1 to 150. **[ran]**
- `SRR10728584.17754091` (`possible_shift`): mate 1: 1 record on `NT_033778.4` +, read bases 1 to 150; mate 2: 1 record on `NT_033778.4` -, read bases 1 to 150. **[ran]**
- `SRR10728584.30988496` (`possible_shift`): mate 1: 1 record on `NT_033778.4` +, read bases 1 to 150; mate 2: 1 record on `NT_033778.4` -, read bases 1 to 150. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 1 direct example have `24M4D31M`, `25M4D30M`, and those of the 4 others have `25M4D30M` (1 of these is in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: the same sets of values in both groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

**Beside itself in part L,** line 480. On the long reads the pattern with the most molecules is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 4, 0 read bases inserted between the two bases, smaller flank 5+, with 164 of 166 molecules (98.8%). On the pairs of ISO1 it is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 4, 0 read bases inserted between the two bases, smaller flank 5+, with 57 of 58 molecules (98.3%). **The same pattern in both samples.** **[ran]** The two samples have no molecule in common, and no molecule of one is set beside a molecule of the other. **[read]** (the specification)

**The other sites in the two samples:** on the long reads, candidate at 13,337,540 to 13,337,606, candidate at 13,337,540 to 13,337,610, context at 13,336,380 to 13,337,504. On the pairs, candidate at 13,337,540 to 13,337,606, candidate at 13,337,540 to 13,337,610, context at 13,336,380 to 13,337,504. **The same candidates and context sites.** **[ran]**

The same sites, each within its sample: **[ran]**

| Relation | Site | Long reads: molecules | `direct` | Without an inserted base | `direct_here_and_not_at_drawn` | Pairs: molecules | `direct` | Without an inserted base | `direct_here_and_not_at_drawn` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `context` | 13,336,380 to 13,337,504 | 166 | 166 | 166 | 165 | 56 | 56 | 56 | 47 |
| `candidate` | 13,337,540 to 13,337,606 | 166 | 166 | 166 | 165 | 59 | 59 | 59 | 57 |
| `candidate` | 13,337,540 to 13,337,610 | 166 | 166 | 1 | 165 | 38 | 38 | 1 | 38 |

**Direct at another site by which mate** (`short/inspect.sites.tsv`): at the context 13,336,380 to 13,337,504, 47 pairs are direct there and not at the drawn intron, 45 of them by a mate that also has a row at the drawn intron and 2 by the other mate only; at the candidate 13,337,540 to 13,337,606, 57 pairs are direct there and not at the drawn intron, 57 of them by a mate that also has a row at the drawn intron and 0 by the other mate only; at the candidate 13,337,540 to 13,337,610, 38 pairs are direct there and not at the drawn intron, 38 of them by a mate that also has a row at the drawn intron and 0 by the other mate only. **[ran]**

#### Line 533: `CG3019`, `NC_004354.4`, 1,033,408 to 1,040,986 (`targeted`, `boundary`), the pairs of ISO1

**The molecules by class** (`short/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 46 | 46 | 0 | 0 | 46 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`short/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 46 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | 46 | 100.0% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+. It has 46 of the 46 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`short/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 124 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | `parent_without_intron` | 74 |
| `possible_shift` | before | . | 1 | 0 | 5+ | `not_aligned` | 50 |

**Where the two read bases lie, by molecule** (`short/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `gene_contig` | 23 |
| `possible_shift` | `unplaced` | 14 |
| `possible_shift` | `conflicting` | 9 |

**Each other site, by its relation** (`short/inspect.sites.tsv`). The offsets are the start and the end of the site less those of the drawn intron: **[ran]**

| Relation | Site start | Site end | Start offset | End offset | Molecules | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` | `shared_with_drawn` | `direct_at_both` | `direct_here_and_not_at_drawn` | Of those, without an inserted base | Of those, by a mate with a row at the drawn intron |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `candidate` | 1,033,402 | 1,040,981 | -6 | -5 | 46 | 46 | 46 | 0 | 0 | 0 | 0 | 44 | 0 | 44 | 44 | 44 |

**The distinct molecules** (`short/inspect.candidates.tsv`): of the 46 molecules of the drawn intron, 46 are not direct there. Of those, 44 also meet the direct criterion at a candidate, 44 at a candidate without an inserted base, 0 at more than one candidate, and 0 at a context site and no candidate. **[ran]**

No molecule that is not direct at the drawn intron is direct at more than one candidate: there is no tie. **[ran]**

**The two halves of the condition** (`short/inspect.summary.json`): of the 46 molecules, 46 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`short/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`short/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`short/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10728584.16580072` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 35298696 | 1 | `NM_001272187.2` | 1 | `direct` | + | 44 to 193 | 1 to 150 | 150 | 0, 0 | `60M` |
| `SRR10728584.16580072` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 35298697 | 1 | `NM_001258528.2` | 1 | `direct` | + | 44 to 193 | 1 to 150 | 150 | 0, 0 | `60M` |
| `SRR10728584.16580072` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 35298698 | 1 | `NM_001258529.2` | 1 | `direct` | + | 44 to 193 | 1 to 150 | 150 | 0, 0 | `60M` |
| `SRR10728584.16580072` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 35298699 | 1 | `NM_057408.6` | 1 | `direct` | + | 44 to 193 | 1 to 150 | 150 | 0, 0 | `60M` |
| `SRR10728584.16580072` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 35298700 | 1 | `NM_206601.3` | 1 | `possible_shift` | + | 44 to 194 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.16580072` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 35298701 | 1 | `NM_206600.3` | 1 | `possible_shift` | + | 44 to 194 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595453 | 1 | `NM_001258529.2` | 1 | `direct` | - | 1 to 128 | 1 to 128 | 150 | 22, 0 | `60M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595454 | 1 | `NM_001272187.2` | 1 | `direct` | - | 1 to 128 | 1 to 128 | 150 | 22, 0 | `60M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595455 | 1 | `NM_001258528.2` | 1 | `direct` | - | 1 to 128 | 1 to 128 | 150 | 22, 0 | `60M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595456 | 1 | `NM_057408.6` | 1 | `direct` | - | 1 to 128 | 1 to 128 | 150 | 22, 0 | `60M` |
| `SRR10728584.29411399` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 62595457 | 1 | `NM_206600.3` | 1 | `possible_shift` | - | 1 to 129 | 1 to 128 | 150 | 22, 0 | `29M1D30M` |
| `SRR10728584.29411399` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 62595458 | 1 | `NM_206601.3` | 1 | `possible_shift` | - | 1 to 129 | 1 to 128 | 150 | 22, 0 | `29M1D30M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595459 | 2 | `NM_001258529.2` | 1 | `direct` | + | 1 to 109 | 42 to 150 | 150 | 41, 0 | `53M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595460 | 2 | `NM_001258528.2` | 1 | `direct` | + | 1 to 109 | 42 to 150 | 150 | 41, 0 | `53M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595461 | 2 | `NM_001272187.2` | 1 | `direct` | + | 1 to 109 | 42 to 150 | 150 | 41, 0 | `53M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595462 | 2 | `NM_057408.6` | 1 | `direct` | + | 1 to 109 | 42 to 150 | 150 | 41, 0 | `53M` |
| `SRR10728584.29411399` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 62595463 | 2 | `NM_206601.3` | 1 | `possible_shift` | + | 1 to 110 | 42 to 150 | 150 | 41, 0 | `29M1D18M` |
| `SRR10728584.29411399` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 62595464 | 2 | `NM_206600.3` | 1 | `possible_shift` | + | 1 to 110 | 42 to 150 | 150 | 41, 0 | `29M1D18M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626769 | 1 | `NM_001272187.2` | 1 | `direct` | + | 63 to 197 | 1 to 135 | 150 | 0, 15 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626770 | 1 | `NM_001258528.2` | 1 | `direct` | + | 63 to 197 | 1 to 135 | 150 | 0, 15 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626771 | 1 | `NM_057408.6` | 1 | `direct` | + | 63 to 197 | 1 to 135 | 150 | 0, 15 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626772 | 1 | `NM_001258529.2` | 1 | `direct` | + | 63 to 197 | 1 to 135 | 150 | 0, 15 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 67626773 | 1 | `NM_206601.3` | 1 | `possible_shift` | + | 63 to 198 | 1 to 135 | 150 | 0, 15 | `29M1D30M` |
| `SRR10728584.31787923` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 67626774 | 1 | `NM_206600.3` | 1 | `possible_shift` | + | 63 to 198 | 1 to 135 | 150 | 0, 15 | `29M1D30M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626775 | 2 | `NM_001258528.2` | 1 | `direct` | - | 63 to 197 | 1 to 135 | 150 | 15, 0 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626776 | 2 | `NM_001272187.2` | 1 | `direct` | - | 63 to 197 | 1 to 135 | 150 | 15, 0 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626777 | 2 | `NM_001258529.2` | 1 | `direct` | - | 63 to 197 | 1 to 135 | 150 | 15, 0 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626778 | 2 | `NM_057408.6` | 1 | `direct` | - | 63 to 197 | 1 to 135 | 150 | 15, 0 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 67626779 | 2 | `NM_206601.3` | 1 | `possible_shift` | - | 63 to 198 | 1 to 135 | 150 | 15, 0 | `29M1D30M` |
| `SRR10728584.31787923` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 67626780 | 2 | `NM_206600.3` | 1 | `possible_shift` | - | 63 to 198 | 1 to 135 | 150 | 15, 0 | `29M1D30M` |
| `SRR10728584.33093304` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 70389062 | 1 | `NM_206601.3` | 1 | `possible_shift` | - | 78 to 192 | 1 to 114 | 150 | 36, 0 | `14M1D30M` |
| `SRR10728584.33093304` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 70389063 | 1 | `NM_206600.3` | 1 | `possible_shift` | - | 78 to 192 | 1 to 114 | 150 | 36, 0 | `14M1D30M` |
| `SRR10728584.33093304` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 70389068 | 2 | `NM_206600.3` | 1 | `possible_shift` | + | 78 to 193 | 1 to 115 | 150 | 0, 35 | `14M1D30M` |
| `SRR10728584.33093304` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 70389069 | 2 | `NM_206601.3` | 1 | `possible_shift` | + | 78 to 193 | 1 to 115 | 150 | 0, 35 | `14M1D30M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003658 | 1 | `NM_001272187.2` | 1 | `direct` | - | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003659 | 1 | `NM_001258529.2` | 1 | `direct` | - | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003660 | 1 | `NM_057408.6` | 1 | `direct` | - | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003661 | 1 | `NM_001258528.2` | 1 | `direct` | - | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87003662 | 1 | `NM_206601.3` | 1 | `possible_shift` | - | 59 to 209 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.40890283` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87003663 | 1 | `NM_206600.3` | 1 | `possible_shift` | - | 59 to 209 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003664 | 2 | `NM_001258528.2` | 1 | `direct` | + | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003665 | 2 | `NM_001258529.2` | 1 | `direct` | + | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003666 | 2 | `NM_057408.6` | 1 | `direct` | + | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003667 | 2 | `NM_001272187.2` | 1 | `direct` | + | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87003668 | 2 | `NM_206601.3` | 1 | `possible_shift` | + | 59 to 209 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.40890283` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87003669 | 2 | `NM_206600.3` | 1 | `possible_shift` | + | 59 to 209 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `29M1D30M` (12 rows), `14M1D30M` (4 rows), `29M1D18M` (2 rows). **[ran]**

Every genome record of the examples (`short/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10728584.16580072` | 1 | 43091 | `NC_004354.4` | 1,040,982 to 1,041,088 | + | 44 to 150 | 150 | 60 | primary |
| `SRR10728584.16580072` | 1 | 43092 | `NC_004354.4` | 1,033,359 to 1,033,406 | + | 1 to 48 | 150 | 60 | supplementary |
| `SRR10728584.16580072` | 2 | 43093 | `NC_004354.4` | 1,041,059 to 1,041,208 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.29411399` | 1 | 77135 | `NC_004354.4` | 1,033,294 to 1,033,406 | - | 38 to 150 | 150 | 60 | primary |
| `SRR10728584.29411399` | 1 | 77136 | `NC_004354.4` | 1,040,982 to 1,041,023 | - | 1 to 42 | 150 | 60 | supplementary |
| `SRR10728584.29411399` | 2 | 77137 | `NC_004354.4` | 1,033,275 to 1,033,406 | + | 1 to 132 | 150 | 60 | primary |
| `SRR10728584.31787923` | 1 | 83276 | `NC_004354.4` | 1,040,982 to 1,041,092 | + | 25 to 135 | 150 | 60 | primary |
| `SRR10728584.31787923` | 2 | 83277 | `NC_004354.4` | 1,040,982 to 1,041,092 | - | 1 to 111 | 150 | 60 | primary |
| `SRR10728584.33093304` | 1 | 86726 | `NC_004354.4` | 1,040,982 to 1,041,086 | - | 1 to 105 | 150 | 60 | primary |
| `SRR10728584.33093304` | 2 | 86727 | `NC_004354.4` | 1,040,982 to 1,041,087 | + | 10 to 115 | 150 | 60 | primary |
| `SRR10728584.40890283` | 1 | 106737 | `NC_004354.4` | 1,040,982 to 1,041,103 | - | 1 to 122 | 150 | 60 | primary |
| `SRR10728584.40890283` | 1 | 106738 | `NC_004354.4` | 1,033,374 to 1,033,406 | - | 118 to 150 | 150 | 60 | supplementary |
| `SRR10728584.40890283` | 2 | 106739 | `NC_004354.4` | 1,040,982 to 1,041,103 | + | 29 to 150 | 150 | 60 | primary |
| `SRR10728584.40890283` | 2 | 106740 | `NC_004354.4` | 1,033,374 to 1,033,406 | + | 1 to 33 | 150 | 60 | supplementary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10728584.40890283` (`possible_shift`): mate 1: 2 records on `NC_004354.4` -, read bases 1 to 122, 118 to 150; mate 2: 2 records on `NC_004354.4` +, read bases 29 to 150, 1 to 33. **[ran]**
- `SRR10728584.33093304` (`possible_shift`): mate 1: 1 record on `NC_004354.4` -, read bases 1 to 105; mate 2: 1 record on `NC_004354.4` +, read bases 10 to 115. **[ran]**
- `SRR10728584.16580072` (`possible_shift`): mate 1: 2 records on `NC_004354.4` +, read bases 44 to 150, 1 to 48; mate 2: 1 record on `NC_004354.4` -, read bases 1 to 150. **[ran]**
- `SRR10728584.31787923` (`possible_shift`): mate 1: 1 record on `NC_004354.4` +, read bases 25 to 135; mate 2: 1 record on `NC_004354.4` -, read bases 1 to 111. **[ran]**
- `SRR10728584.29411399` (`possible_shift`): mate 1: 2 records on `NC_004354.4` -, read bases 38 to 150, 1 to 42; mate 2: 1 record on `NC_004354.4` +, read bases 1 to 132. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

**Beside itself in part L,** line 533. On the long reads the pattern with the most molecules is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+, with 142 of 142 molecules (100.0%). On the pairs of ISO1 it is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+, with 46 of 46 molecules (100.0%). **The same pattern in both samples.** **[ran]** The two samples have no molecule in common, and no molecule of one is set beside a molecule of the other. **[read]** (the specification)

**The other sites in the two samples:** on the long reads, candidate at 1,033,402 to 1,040,981. On the pairs, candidate at 1,033,402 to 1,040,981. **The same candidates and context sites.** **[ran]**

The same sites, each within its sample: **[ran]**

| Relation | Site | Long reads: molecules | `direct` | Without an inserted base | `direct_here_and_not_at_drawn` | Pairs: molecules | `direct` | Without an inserted base | `direct_here_and_not_at_drawn` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `candidate` | 1,033,402 to 1,040,981 | 77 | 77 | 77 | 77 | 46 | 46 | 46 | 44 |

**Direct at another site by which mate** (`short/inspect.sites.tsv`): at the candidate 1,033,402 to 1,040,981, 44 pairs are direct there and not at the drawn intron, 44 of them by a mate that also has a row at the drawn intron and 0 by the other mate only. **[ran]**


### What run 013 changed at the three introns

**What run 013 changed** (`short/inspect.changed_rows.tsv`, from `docs/dev/run-reports/013/compare/rule.changed_rows.tsv` of this checkout; the job wrote "the table of changed rows is in the checkout"). The script printed (`provenance/run-logs/C.changed.txt`): **[ran]**

```
0 changed rows at 3 drawn introns
```

`short/inspect.changed_rows.tsv`, whole: **[ran]**

| Selection | Stratum | Line | Gene | Contig | Drawn start | Drawn end | Changed rows | Their molecules | Rows by the category before and after |
|---|---|---:|---|---|---:|---:|---:|---:|---|
| draw | boundary | 842 | `CG40196` | `NT_033778.4` | 1,516,662 | 1,521,331 | 0 | 0 | `.` |
| targeted | boundary | 480 | `CG2033` | `NC_004354.4` | 13,337,540 | 13,337,602 | 0 | 0 | `.` |
| targeted | boundary | 533 | `CG3019` | `NC_004354.4` | 1,033,408 | 1,040,986 | 0 | 0 | `.` |

**None of the rows that run 013 changed is at one of the three introns of this step.** The specification says that in the report of run 013 as it was proposed none of the 37 is: the table of this checkout gives 0. **[ran]**


## 11. Step D, apart from the three groups: the joint intron on the pairs of ISO1

**This is one more targeted comparison, added after run 013, and apart from the three introns of step C.** The intron of line 669 loses its call on the pairs in another way than on the long reads. The tables of this step are of the rows of run 010. **[read]** (the specification)

Step D printed (`provenance/run-logs/D.molecules.txt` and `D.records.txt`): **[ran]**

```
1 drawn introns, 1 sites, 0 drawn introns with a candidate, 0 with a context site
6 transcript records and 10 genome records of 5 molecules
```

Neither command stopped. `--lines 669` took the one line. **[ran]**

**What is known beforehand, from the committed table of run 012,** statement by statement: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| The intron is line 439 of the short table | line 439 of `docs/dev/run-reports/012/short/aligned.introns.tsv`, with the header as line 1 | holds |
| On the pairs the intron has 599 molecules, of which 585 count | 599 molecules, 585 that count | holds |
| None is direct | 0 direct | holds |
| `aligned_5` leaves 0, `boundary_aligned` 161, and `not_crossed` 208 (the table of run 012) | 0, 161, and 208 in that table | holds |
| No molecule can be of the class `possible_shift` | 0 of that class | holds |
| There is no other site | 0 candidates and 0 context sites | holds |
| On the long reads the same intron has 162 molecules that count and 4 direct ones (step A) | 162 and 4 | holds |


#### Line 669: `CG32602`, `NC_004354.4`, 14,282,191 to 14,282,248 (`singleton`, `joint`), the pairs of ISO1

**The molecules by class** (`short/joint.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 599 | 585 | 0 | 0 | 0 | 426 | 159 | 14 |

**What the records do at the junction, by molecule** (`short/joint.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 599 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 21 | 0 | 0 | 424 | 70.8% |
| `other` | none | . | 0 | 0 | 3 | 115 | 19.2% |
| `other` | before | . | 14 | 0 | 0 | 35 | 5.8% |
| `left_out` | both | D | 21 | 0 | 0 | 7 | 1.2% |
| `other` | mixed | mixed | mixed | mixed | mixed | 4 | 0.7% |
| `other` | before | . | 21 | 0 | 0 | 3 | 0.5% |
| `left_out` | mixed | mixed | mixed | mixed | mixed | 3 | 0.5% |
| `left_out` | none | . | 0 | 0 | 3 | 3 | 0.5% |
| `crossed` | both | D | 6 | 0 | 4 | 1 | 0.2% |
| `crossed` | mixed | mixed | mixed | mixed | mixed | 1 | 0.2% |
| `other` | before | . | 20 | 0 | 0 | 1 | 0.2% |
| `other` | none | . | 0 | 0 | 2 | 1 | 0.2% |
| `left_out` | both | D | 6 | 0 | 5+ | 1 | 0.2% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 21, 0 read bases inserted between the two bases, smaller flank 0. It has 424 of the 599 molecules (70.8%), so **one pattern holds most molecules of the intron**. 8 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`short/joint.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 757 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 21 | 0 | 0 | `elsewhere` | 508 |
| `other` | none | . | 0 | 0 | 3 | `elsewhere` | 173 |
| `other` | before | . | 14 | 0 | 0 | `elsewhere` | 49 |
| `left_out` | both | D | 21 | 0 | 0 | `parent_with_intron` | 13 |
| `left_out` | none | . | 0 | 0 | 3 | `parent_with_intron` | 6 |
| `other` | before | . | 21 | 0 | 0 | `elsewhere` | 3 |
| `crossed` | both | D | 18 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 6 | 0 | 4 | `elsewhere` | 1 |
| `other` | before | . | 20 | 0 | 0 | `elsewhere` | 1 |
| `other` | none | . | 0 | 0 | 2 | `elsewhere` | 1 |
| `left_out` | both | D | 6 | 0 | 5+ | `parent_with_intron` | 1 |

**Where the two read bases lie, by molecule** (`short/joint.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `gene_contig` | 426 |
| `other` | `gene_contig` | 159 |
| `left_out` | `gene_contig` | 14 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`short/joint.summary.json`): of the 599 molecules, 0 have five aligned bases on each side on a row that counts, 161 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`short/joint.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`short/joint.examples.tsv`): 5 molecules, chosen by the script: 2 `crossed`, 3 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`short/joint.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10728584.466855` | `other` | drawn, 14,282,191 to 14,282,248 | 978885 | 2 | `NM_001382061.1` | 2 | `other` | + | 4,267 to 4,437 | 1 to 150 | 150 | 0, 0 | `6M7D3M14D30M` |
| `SRR10728584.2679201` | `other` | drawn, 14,282,191 to 14,282,248 | 5672463 | 1 | `NM_001382061.1` | 2 | `other` | - | 4,214 to 4,384 | 1 to 150 | 150 | 0, 0 | `6M21D33M` |
| `SRR10728584.7884587` | `other` | drawn, 14,282,191 to 14,282,248 | 16761070 | 2 | `NM_001382061.1` | 2 | `other` | - | 4,249 to 4,419 | 1 to 150 | 150 | 0, 0 | `6M7D3M14D30M` |
| `SRR10728584.11282674` | `crossed` | drawn, 14,282,191 to 14,282,248 | 24007145 | 1 | `NM_001382061.1` | 2 | `crossed` | + | 4,239 to 4,409 | 1 to 150 | 150 | 0, 0 | `26M21D13M` |
| `SRR10728584.11282674` | `crossed` | drawn, 14,282,191 to 14,282,248 | 24007188 | 2 | `NM_001382061.1` | 2 | `crossed` | - | 4,249 to 4,419 | 1 to 150 | 150 | 0, 0 | `26M21D13M` |
| `SRR10728584.23050073` | `crossed` | drawn, 14,282,191 to 14,282,248 | 49036893 | 2 | `NM_001382061.1` | 2 | `crossed` | + | 4,246 to 4,416 | 1 to 150 | 150 | 0, 0 | `26M21D13M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `26M21D13M` (3 rows); `other`: `6M7D3M14D30M` (2 rows), `6M21D33M` (1 row). **[ran]**

Every genome record of the examples (`short/joint.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10728584.11282674` | 1 | 29149 | `NC_004354.4` | 14,279,129 to 14,279,278 | + | 1 to 150 | 150 | 48 | primary |
| `SRR10728584.11282674` | 2 | 29150 | `NC_004354.4` | 14,279,139 to 14,279,288 | - | 1 to 150 | 150 | 47 | primary |
| `SRR10728584.23050073` | 1 | 59960 | `NC_004354.4` | 14,280,270 to 14,280,419 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.23050073` | 2 | 59961 | `NC_004354.4` | 14,280,033 to 14,280,142 | + | 1 to 110 | 150 | 47 | primary |
| `SRR10728584.2679201` | 1 | 7046 | `NC_004354.4` | 14,278,246 to 14,278,395 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.2679201` | 2 | 7047 | `NC_004354.4` | 14,277,983 to 14,278,132 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.466855` | 1 | 1294 | `NC_004354.4` | 14,283,455 to 14,283,604 | - | 1 to 150 | 150 | 4 | primary |
| `SRR10728584.466855` | 2 | 1295 | `NC_004354.4` | 14,282,624 to 14,282,773 | + | 1 to 150 | 150 | 48 | primary |
| `SRR10728584.7884587` | 1 | 20524 | `NC_004354.4` | 14,285,656 to 14,285,805 | + | 1 to 150 | 150 | 18 | primary |
| `SRR10728584.7884587` | 2 | 20525 | `NC_004354.4` | 14,285,688 to 14,285,837 | - | 1 to 150 | 150 | 15 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10728584.11282674` (`crossed`): mate 1: 1 record on `NC_004354.4` +, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` -, read bases 1 to 150. **[ran]**
- `SRR10728584.7884587` (`other`): mate 1: 1 record on `NC_004354.4` +, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` -, read bases 1 to 150. **[ran]**
- `SRR10728584.23050073` (`crossed`): mate 1: 1 record on `NC_004354.4` -, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` +, read bases 1 to 110. **[ran]**
- `SRR10728584.466855` (`other`): mate 1: 1 record on `NC_004354.4` -, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` +, read bases 1 to 150. **[ran]**
- `SRR10728584.2679201` (`other`): mate 1: 1 record on `NC_004354.4` -, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` +, read bases 1 to 150. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**


### Beside the same intron in part L, within each sample

The patterns of line 669 by molecule on the long reads (part L, step A), 162 molecules: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | mixed | mixed | mixed | mixed | mixed | 146 | 90.1% |
| `direct` | none | . | 0 | 0 | 5+ | 4 | 2.5% |
| `other` | before | . | 14 | 0 | 0 | 3 | 1.9% |
| `other` | none | . | 0 | 0 | 3 | 3 | 1.9% |
| `crossed` | both | D | 21 | 0 | 0 | 2 | 1.2% |
| `crossed` | both | D | 6 | 0 | 3 | 2 | 1.2% |
| `possible_shift` | after | . | 1 | 0 | 5+ | 1 | 0.6% |
| `crossed` | both | D | 59 | 0 | 0 | 1 | 0.6% |

The patterns of line 669 by molecule on the pairs of ISO1 (this step), 599 molecules: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 21 | 0 | 0 | 424 | 70.8% |
| `other` | none | . | 0 | 0 | 3 | 115 | 19.2% |
| `other` | before | . | 14 | 0 | 0 | 35 | 5.8% |
| `left_out` | both | D | 21 | 0 | 0 | 7 | 1.2% |
| `other` | mixed | mixed | mixed | mixed | mixed | 4 | 0.7% |
| `other` | before | . | 21 | 0 | 0 | 3 | 0.5% |
| `left_out` | mixed | mixed | mixed | mixed | mixed | 3 | 0.5% |
| `left_out` | none | . | 0 | 0 | 3 | 3 | 0.5% |
| `crossed` | both | D | 6 | 0 | 4 | 1 | 0.2% |
| `crossed` | mixed | mixed | mixed | mixed | mixed | 1 | 0.2% |
| `other` | before | . | 20 | 0 | 0 | 1 | 0.2% |
| `other` | none | . | 0 | 0 | 2 | 1 | 0.2% |
| `left_out` | both | D | 6 | 0 | 5+ | 1 | 0.2% |

On the long reads the pattern with the most molecules is `crossed` molecules whose rows of that class have more than one pattern (`mixed`), with 146 of 162 molecules (90.1%). On the pairs it is class `crossed`: both bases lack a read base, crossed by `D`, gap 21, 0 read bases inserted between the two bases, smaller flank 0, with 424 of 599 (70.8%). **Not the same pattern.** Of the 8 patterns of the long reads and the 13 of the pairs, 4 are in both tables. **[ran]** The two tables are each of one sample. No molecule of one sample is paired with a molecule of the other. **[read]** (the specification)

The three numbers of the joint failure, each within its sample: **[ran]**

|  | Long reads | Pairs of ISO1 |
|---|---:|---:|
| Molecules | 162 | 599 |
| That count | 162 | 585 |
| `direct` | 4 | 0 |
| With five aligned bases on each side on a row | 21 | 0 |
| With both boundary bases on a row | 157 | 161 |
| With each on another row and both on none | 17 | 0 |


### What run 013 changed at this intron

**What run 013 changed** (`short/joint.changed_rows.tsv`, from `docs/dev/run-reports/013/compare/rule.changed_rows.tsv` of this checkout; the job wrote "the table of changed rows is in the checkout"). The script printed (`provenance/run-logs/D.changed.txt`): **[ran]**

```
13 changed rows at 1 drawn introns
```

`short/joint.changed_rows.tsv`, whole: **[ran]**

| Selection | Stratum | Line | Gene | Contig | Drawn start | Drawn end | Changed rows | Their molecules | Rows by the category before and after |
|---|---|---:|---|---|---:|---:|---:|---:|---|
| singleton | joint | 669 | `CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | 13 | 13 | `parent_with_intron>unclear:13` |

**13 changed rows of 13 molecules are at this intron,** `parent_with_intron>unclear:13`. The specification gives 13 rows of 13 molecules, all from `parent_with_intron` to `unclear`, from the report of run 013 as it was proposed: this holds. **[ran]**

The tables of this step are of the rows of run 010, before that change. The report of run 013 gives the support of this intron as 585 before the change and 595 after it (`docs/dev/run-reports/013/compare/rule.introns.tsv`). This run did not count the support of run 013 again. **[read]**


## 12. Step E: resources

Wall time and maximum resident set size of every `samtools` and `python` command, each under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | `inspect_draw.py molecules`, part L | 8.20 | 1,575,100 | 1.50 | 0 | `provenance/time/A.molecules.time` |
| B | `samtools view` of `TX_BAM` | 14.38 | 12,288 | 0.01 | 0 | `provenance/time/B.samtools_view.time` |
| B | `inspect_draw.py records`, part L | 26.00 | 23,808 | 0.02 | 0 | `provenance/time/B.records.time` |
| C | `inspect_draw.py molecules --shared-only` | 1.33 | 259,504 | 0.25 | 0 | `provenance/time/C.molecules.time` |
| C | `samtools view` of `bam/transcripts.bam` of run 010 | 196.91 | 10,368 | 0.01 | 0 | `provenance/time/C.samtools_view.time` |
| C | `inspect_draw.py records` | 197.34 | 22,272 | 0.02 | 0 | `provenance/time/C.records.time` |
| C | `inspect_draw.py changed --shared-only` | 0.30 | 20,736 | 0.02 | 0 | `provenance/time/C.changed.time` |
| D | `inspect_draw.py molecules --lines 669` | 1.12 | 260,280 | 0.25 | 0 | `provenance/time/D.molecules.time` |
| D | `samtools view` of `bam/transcripts.bam` of run 010 | 190.79 | 10,368 | 0.01 | 0 | `provenance/time/D.samtools_view.time` |
| D | `inspect_draw.py records` | 191.72 | 23,424 | 0.02 | 0 | `provenance/time/D.records.time` |
| D | `inspect_draw.py changed --lines 669` | 2.14 | 21,120 | 0.02 | 0 | `provenance/time/D.changed.time` |

The seconds of each step as the job scripts counted them (`provenance/run-logs/*.seconds.JOB.txt`): **[ran]**

| Job | Script | Step | Seconds |
|---|---|---|---:|
| 41722659 | part_L | step A | 8 |
| 41722659 | part_L | step B | 26 |
| 41722660 | step_C | step C | 199 |
| 41722661 | step_D | step D | 198 |

**The bytes written,** from the sizes that each job took of its files at its end (`provenance/run-logs/sizes_and_lines.L.tsv`, `.C.tsv`, and `.D.tsv`). The logs of the run are not counted here: **[ran]**

|  | Files | Bytes | The three largest |
|---|---:|---:|---|
| Steps A and B: `long/inspect.*` | 11 | 1,272,825 | `inspect.molecules.tsv` 786,584, `inspect.transcript_records.tsv` 263,468, `inspect.examples.tsv` 110,735 |
| Step C: `short/inspect.*` | 12 | 107,439 | `inspect.molecules.tsv` 54,991, `inspect.transcript_records.tsv` 22,206, `inspect.examples.tsv` 16,845 |
| Step D: `short/joint.*` | 12 | 140,707 | `joint.molecules.tsv` 131,482, `joint.summary.json` 2,023, `joint.genome_records.tsv` 1,487 |


## 13. Which of the things known beforehand hold

Which of the things that the specification says are known beforehand hold, step by step. Each statement is set beside what the run found in the section of its step: **[ran]**

| Step | Section |  |
|---|---|---|
| Step A, part L: the sites, the two targeted introns, the molecules at each of the fifteen introns, and the joint failure | 7 and 8 | every statement holds |
| Step C: the sites and the molecules of the three introns on the pairs of ISO1 | 10 | every statement holds |
| Step D: the joint intron on the pairs of ISO1 | 11 | every statement holds |


## 14. Known limits

- **[read]** No truth. A molecule that is not direct at the drawn intron and also meets the direct criterion at a candidate says nothing about where it came from. (the specification)
- **[read]** Fifteen introns, of which two were chosen. Three from a stratum of 22 give no rate. (the specification)
- **[read]** The classes go by the transcript record at the junction. Two transcripts of a gene, or the two mates of a pair, can give one molecule two classes at one intron, and the first in the order of the script counts. Direct evidence comes first. (the specification)
- **[read]** A site is an annotated intron of the gene that has rows. An annotated intron without a supporting record is not in the tables, and an intron that is not annotated cannot be a site at all. The 50 bases are for finding sites, and are no claim about how far a junction can shift. (the specification)
- **[read]** A molecule that is direct at two candidates is counted at each, and once among the distinct molecules. The run does not say which of the two it supports. (the specification)
- **[read]** The gap of a pattern is the longest deletion or skip that touches either of the two bases. It is not a distance to another junction. (the specification)
- **[read]** The examples show the records of at most five molecules for an intron. Step B gives spans, and makes no statement on whether a read continues beside a place. (the specification)
- **[read]** Part S is of the rows of run 010, before the short-probe change. (the specification)
- **[inferred]** The sentences of this report on the examples are made by a script from the two tables of records. They count records, contigs, strands, and spans of read bases, and compare strings of `at_the_junction`. They are no reading of what a molecule is.

## 15. Files

In `docs/dev/run-reports/014/`: **[ran]**

| Path | What it is |
|---|---|
| `014-report.md` | This report |
| `long/inspect.sites.tsv`, `.candidates.tsv`, `.patterns.tsv`, `.kinds.tsv`, `.placement.tsv`, `.row_pairs.tsv`, `.examples.tsv`, `.transcript_records.tsv`, `.genome_records.tsv`, `.summary.json` | Part L, steps A and B |
| `short/inspect.` and the same ten endings, and `short/inspect.changed_rows.tsv` | Step C |
| `short/joint.` and the same ten endings, and `short/joint.changed_rows.tsv` | Step D |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of the three tables that stay on scratch |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package lists of the two environments |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

Every table of the three parts has the `selection`, the `stratum`, and the line of the draw. No BAM or SAM file and no table of records of run 012 is in the folder. **[ran]**

The tables that stay on scratch, 3 files, 973,057 bytes (`left-on-cluster.tsv`): `inspect.molecules.tsv` of each part and `joint.molecules.tsv` of step D. They hold the read names of every molecule of their introns: **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run014/work/long/inspect.molecules.tsv` | 786,584 | 3,326 | `16d5c1ab423852bdaa08c3d439730649c72cb820cb4cd8a47f7ca34c6bcae6dc` |
| `/scratch/rranallo-benavidez/retrodetector-work/run014/work/short/inspect.molecules.tsv` | 54,991 | 225 | `a732fa3fd924436a9ebaaaf9a3d9868b1454fa84e4035862f1dc0e2f2d772858` |
| `/scratch/rranallo-benavidez/retrodetector-work/run014/work/short/joint.molecules.tsv` | 131,482 | 600 | `707873fdc594ae71f6f85df900d941c6803f610bc9014b710298e750853d5350` |


Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these three files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
