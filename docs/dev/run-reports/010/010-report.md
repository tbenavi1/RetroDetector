# Run report 010: the short-read stages on the pairs of ISO1

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/010-the-short-read-stages-on-the-pairs-of-iso1.md`

Commit: `b2bec05b04dfe370d02c9a5d2019e6040c513e29` on `dev`, the merge of pull request 41, in a new clone. It holds the specification, `docs/dev/benchmarks/tag_places.py`, and `docs/dev/benchmarks/between_genes.py`. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

**No command failed, and no check ended a job script.** The checksum checks and steps A to F ran once each, in the order of the specification, in one job with 32 threads. Step H ran beside it in three tasks of one core each. **[ran]**

**`XA_places_added` of `tags/new.summary.json` is 0, so step G was not run,** and nothing has to be said about it at the top. No genome record is of another length. The three tables of step H equal the committed ones from the third line on. **[ran]**

**This run measures no accuracy.** There is no truth for these reads here. Nothing was compared with the panel of Bai et al., nothing of `docs/dev/truth-sets/bai-panel-curation/` was opened, no default is changed, and no setting was chosen from a table of this run. It used the pairs of ISO1 (SRR10728584) only: it touched no read of Tan et al. and read no file of run 008. **[ran]**

A call here is an intron with ten molecules that are not shown to hold the intron at the gene. `elsewhere` says where a read aligned, away from the intron, and does not establish a copy. This report says of no gene that it has or lacks one. **[read]** (the specification)

## 1. What the run found, in short

1. **Step B.** 87,315,431 mapped records to the transcripts (30,694,240 primary, 56,621,191 supplementary) and 78,941,969 to the genome (78,362,603 primary, 579,366 supplementary). No secondary record in either. **[ran]**

2. **Step C.** In both alignments no record has an `XA` tag, `XA_places_added` is 0, and `SA_places_without_a_record` is 0: every audited `SA` entry had a corresponding alignment record (1,177,239,852 entries in the archived alignment and 1,334,758,502 in the new one). So step G was not run. **[ran]**

3. **Step D.** 99,435 records of 51,509 molecules cross a junction. 495 junctions have ten molecules, in 179 genes. **[ran]**

4. **Step E.** No genome record is of another length. Of the 73,736 pairs of a molecule and a junction, 62,729 are `elsewhere` (85.1%), 7,251 hold the intron at the gene and do not count, 927 lack it there, 269 are unclear, and 2,560 are `not_aligned`. After the stage 370 of 495 junctions meet the minimum, 184 of 240 introns, and 134 of 187 genes by an intron. On resolved molecules alone: 363 junctions and 179 introns. **[ran]**

5. **Step F.** 4,562 of 51,509 molecules have a row at two or more genes, and 4,495 count for two or more. 31 of the 184 called introns, in 28 of the 134 called genes, have a supporting molecule with a row at another gene. Without the molecules that fit another gene better, 184 introns (by edit) and 183 (by edit and clips) would still meet the minimum. Under the stricter rule, which counts a molecule if no mate supporting this intron also has a competing junction record at another gene, or if the within-mate comparison favors this gene: 176 and 175. This describes, and it is no rule. **[ran]**

6. **Step H.** The three tables of the paralog benchmark equal the committed ones from the third line on. **[ran]**


## 2. Code, tools, and environment

- Commit `b2bec05b04dfe370d02c9a5d2019e6040c513e29` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run010/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, after the main job, and after each task of step H (`tracked changes: []` below, and the four `*checkout-status*` files of `provenance/run-logs/` are empty). **[ran]**
- A fresh environment: `conda create --override-channels -c conda-forge python=3.12 pip`, then `python -m pip install -e .` in the checkout. Python 3.12.16, `retrodetector 0.2.0.dev0`. **[ran]**
- `bwa` 0.7.17-r1188 and `samtools` 1.16.1 in an environment of their own, as the specification names them. This `samtools` uses htslib 1.21, as in runs 006 and 009. **[ran]**
- **Threads: 32** for the main job (`provenance/run-logs/main.threads.41708237.txt`), which is `-t` of the two `bwa mem` commands. Every other command ran on one thread. Step H ran on one core for each table. **[ran]**
- GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package lists of the two environments are in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit: b2bec05b04dfe370d02c9a5d2019e6040c513e29
tracked changes: []
python: Python 3.12.16
pip: pip 26.3.1 from /scratch/rranallo-benavidez/retrodetector-work/run010/env/lib/python3.12/site-packages/pip (python 3.12)
retrodetector: retrodetector 0.2.0.dev0
samtools: samtools 1.16.1 Using htslib 1.21 
bwa: Version: 0.7.17-r1188
time: time (GNU Time) 1.9
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 3. Commands and jobs

The run directory is `/scratch/rranallo-benavidez/retrodetector-work/run010/work`, which was new. The names are those of the specification's table of inputs, and `provenance/scripts/common.sh` sets them. The job scripts are in `provenance/scripts/`, and their output in `provenance/slurm/`. **[ran]**

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 14: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41708236 | `rd010_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 4 | 16G | 2026-12-11T11:34:32 | 00:02:45 | COMPLETED, 0:0 | 2614880K | `g-c-1-6-29` |
| 41708237 | `rd010_main` | `provenance/scripts/main.sbatch`: the checksum checks, steps A to G, and the files that stay | 32 | 96G | 2026-12-11T11:38:08 | 01:55:34 | COMPLETED, 0:0 | 58148628K | `g-c-1-4-28` |
| 41708238_1 | `rd010_paralog` | `provenance/scripts/paralog.sbatch`: step H, one read length for a task | 1 | 16G | 2026-12-11T11:38:08 | 00:13:14 | COMPLETED, 0:0 | 484180K | `g-c-1-4-06` |
| 41708238_2 | `rd010_paralog` | `provenance/scripts/paralog.sbatch`: step H, one read length for a task | 1 | 16G | 2026-12-11T11:38:08 | 00:16:04 | COMPLETED, 0:0 | 628460K | `g-c-1-4-06` |
| 41708238_3 | `rd010_paralog` | `provenance/scripts/paralog.sbatch`: step H, one read length for a task | 1 | 16G | 2026-12-11T11:38:08 | 00:19:58 | COMPLETED, 0:0 | 811444K | `g-c-1-4-06` |


The job ids, with what each was for (`provenance/jobids.txt`): **[ran]**

```
setup=41708236
main=41708237 (checks, steps A to G, and the files that stay; 32 cores)
paralog=41708238 (step H: tasks 1 to 3 for read lengths 150, 76, and 45; one core each)
```


The names of the inputs (`provenance/scripts/common.sh`), whole: **[ran]**

```
# Run specification 010: settings shared by the job scripts. Sourced after the lines the specification asks for.
# Written by the HPC agent. Nothing here changes an option of bwa, samtools, retrodetector, or any script of the repository.
R=/scratch/rranallo-benavidez/retrodetector-work/run010
C=$R/RetroDetector
RUN1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector
R1=$RUN1/Downloads/SRR10728584_1.fastq.gz
R2=$RUN1/Downloads/SRR10728584_2.fastq.gz
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
OLD_TX_BAM=$RUN1/results/BAMS/ncbi_dmel/ISO1/transcriptome/short/ncbi_dmel.ISO1.transcriptome.short.sorted.bam
LEGACY=$C/docs/dev/run-reports/001/result-files/Summary/ncbi_dmel/ISO1/short
REP1=$C/docs/dev/run-reports/001
REP4=$C/docs/dev/run-reports/004
REP5=$C/docs/dev/run-reports/005
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} threads=$THREADS start=$(date -Is)" >&2
PS4='+ [$(date +%T)] '
set -x
```


The job script of the checks and of steps A to G (`provenance/scripts/main.sbatch`), whole. Each step is a function with the commands of the specification, and each `bwa`, `samtools`, `retrodetector`, and `python` command is under `/usr/bin/time -v -o`: **[ran]**

```
#!/bin/bash
#SBATCH --job-name=rd010_main
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=36:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run010/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%j.err
# Run specification 010: the checksum checks of the inputs, then steps A to G in the order of the
# specification, in one script (step H is paralog.sbatch). The commands of each step are those of
# the specification. A command that fails ends the script (set -e), and no later step runs.
# Added by the HPC agent, and nothing else:
#   - /usr/bin/time -v around every bwa, samtools, retrodetector, and python command, as the
#     specification asks
#   - the lines that say which step starts, and logs/ for the records of time and of the checks
#   - the standard error of the two bwa mem commands is kept in logs/ (bwa prints its progress there)
#   - step G runs only if XA_places_added of tags/new.summary.json is not 0, as the specification says
#   - step "left": path, size, line count, and SHA-256 of each file that stays on the cluster
#   - STEPS, which names the steps to run (all of them by default), so that a step that has finished
#     need not run again if a later one has to be submitted again
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run010/hpc/scripts/common.sh
S=$C/docs/dev/run-specs/010
B=$C/docs/dev/benchmarks
mkdir -p index bam tags evidence genome compare benchmark
mkdir -p logs
STEPS=${STEPS:-"checks A B C D E F G left"}
echo "threads $THREADS" > logs/main.threads.${SLURM_JOB_ID:-none}.txt
echo "STEPS=[$STEPS]"
which bwa samtools retrodetector python; samtools --version | head -2; retrodetector --version; python --version
bwa 2>&1 | grep -i '^Version' || true
E=evidence/iso1/iso1.junction_evidence.tsv

step_checks() {
# R1 and R2 against downloads.sha256 of run report 001
(cd $RUN1/Downloads && grep -E '  SRR10728584_[12]\.fastq\.gz$' $REP1/provenance/inputs/downloads.sha256 | sha256sum -c -) | tee logs/check.reads.txt
# TX and J against left-on-cluster.tsv of run report 005, and against the digests that the specification gives
for path in $TX $J; do
    awk -F '\t' -v path="$path" '$1 == path {print $4 "  " path}' $REP5/left-on-cluster.tsv
done > logs/run005.expected.sha256
sha256sum -c logs/run005.expected.sha256 | tee logs/check.run005_work.txt
printf '%s  %s\n' a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c $TX \
    cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1 $J > logs/specification.expected.sha256
cmp logs/run005.expected.sha256 logs/specification.expected.sha256
echo "the digests of TX and J in left-on-cluster.tsv of run report 005 are those of the specification" | tee logs/check.specification.txt
# GENOME against left-on-cluster.tsv of run report 004
awk -F '\t' -v path="$GENOME" '$1 == path {print $4 "  " path}' $REP4/left-on-cluster.tsv > logs/run004.expected.sha256
sha256sum -c logs/run004.expected.sha256 | tee logs/check.run004_work.txt
# OLD_TX_BAM against merged_bams.sha256 of run report 001
(cd $RUN1 && grep -E '  results/BAMS/ncbi_dmel/ISO1/transcriptome/short/[^ ]*\.sorted\.bam$' $REP1/provenance/counts/merged_bams.sha256 \
    | sha256sum -c -) | tee logs/check.old_tx_bam.txt
# LEGACY, the three lists, against result-files.sha256 of run report 001
(cd $REP1 && grep -E '  result-files/Summary/ncbi_dmel/ISO1/short/[^ ]*numspannedjunctions\.tsv$' result-files.sha256 | sha256sum -c -) | tee logs/check.legacy.txt
all="logs/check.reads.txt logs/check.run005_work.txt logs/check.run004_work.txt logs/check.old_tx_bam.txt logs/check.legacy.txt"
if [ "$(cat $all | grep -c ': OK$')" -ne 9 ] || [ "$(cat $all | wc -l)" -ne 9 ]; then
    echo "not all nine files were checked" >&2
    exit 1
fi
ls -l $R1 $R2 $TX $J $GENOME $OLD_TX_BAM > logs/inputs.ls.txt
}

step_A() {
/usr/bin/time -v -o logs/A.bwa_index.transcripts.time bwa index -p index/transcripts $TX
/usr/bin/time -v -o logs/A.bwa_index.genome.time bwa index -p index/genome $GENOME
}

step_B() {
RG='@RG\tID:SRR10728584\tSM:ISO1\tPL:ILLUMINA'
/usr/bin/time -v -o logs/B.bwa_mem.transcripts.time \
bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t $THREADS -R "$RG" \
    index/transcripts $R1 $R2 2> logs/B.bwa_mem.transcripts.stderr.txt \
    | /usr/bin/time -v -o logs/B.samtools_view.transcripts.time samtools view -F 4 -b -o bam/transcripts.bam -
/usr/bin/time -v -o logs/B.bwa_mem.genome.time \
bwa mem -K 100000000 -t $THREADS -R "$RG" \
    index/genome $R1 $R2 2> logs/B.bwa_mem.genome.stderr.txt \
    | /usr/bin/time -v -o logs/B.samtools_view.genome.time samtools view -F 4 -b -o bam/genome.bam -
/usr/bin/time -v -o logs/B.flagstat.transcripts.time samtools flagstat bam/transcripts.bam > bam/transcripts.flagstat.txt
/usr/bin/time -v -o logs/B.flagstat.genome.time samtools flagstat bam/genome.bam > bam/genome.flagstat.txt
cat bam/transcripts.flagstat.txt bam/genome.flagstat.txt
}

step_C() {
old_xa=$(/usr/bin/time -v -o logs/C.count.old_xa.time samtools view -c -d XA $OLD_TX_BAM)
old_sa=$(/usr/bin/time -v -o logs/C.count.old_sa.time samtools view -c -d SA $OLD_TX_BAM)
new_xa=$(/usr/bin/time -v -o logs/C.count.new_xa.time samtools view -c -d XA bam/transcripts.bam)
new_sa=$(/usr/bin/time -v -o logs/C.count.new_sa.time samtools view -c -d SA bam/transcripts.bam)
printf 'old_xa\t%s\nold_sa\t%s\nnew_xa\t%s\nnew_sa\t%s\n' $old_xa $old_sa $new_xa $new_sa | tee logs/C.direct_counts.tsv
/usr/bin/time -v -o logs/C.collate.archive.time samtools collate -O -u $OLD_TX_BAM tags/archive.collate \
    | /usr/bin/time -v -o logs/C.samtools_view.archive.time samtools view -h - \
    | /usr/bin/time -v -o logs/C.tag_places.archive.time python $B/tag_places.py --made tags/archive.made.tsv \
        --summary tags/archive.summary.json > /dev/null
/usr/bin/time -v -o logs/C.samtools_view.new.time samtools view -h bam/transcripts.bam \
    | /usr/bin/time -v -o logs/C.tag_places.new.time python $B/tag_places.py --made tags/new.made.tsv \
        --summary tags/new.summary.json > /dev/null
/usr/bin/time -v -o logs/C.tag_audit.time \
python $S/tag_audit.py --alignment archive tags/archive.summary.json $old_xa $old_sa \
    --alignment new tags/new.summary.json $new_xa $new_sa --out tags/audit.tsv
cat tags/audit.tsv
python -c "import json; print(json.load(open('tags/new.summary.json'))['XA_places_added'])" > logs/C.new_XA_places_added.txt
cat logs/C.new_XA_places_added.txt
}

step_D() {
/usr/bin/time -v -o logs/D.samtools_view.time samtools view -h bam/transcripts.bam \
    | /usr/bin/time -v -o logs/D.junction_evidence.time retrodetector junction-evidence \
    --junctions $J --outdir evidence --prefix iso1
}

step_E() {
cut -f3 $E | tail -n +2 | sort -u > genome/read_names.txt
/usr/bin/time -v -o logs/E.samtools_view.time samtools view -N genome/read_names.txt -o genome/supporting.sam bam/genome.bam
/usr/bin/time -v -o logs/E.genome_evidence.time \
retrodetector genome-evidence --junctions $J --evidence $E \
    --sam genome/supporting.sam --outdir genome --prefix iso1 --probe 10
}

step_F() {
/usr/bin/time -v -o logs/F.samtools_view.time samtools view bam/transcripts.bam \
    | /usr/bin/time -v -o logs/F.distances.time python $B/between_genes.py distances \
    --evidence $E --out compare/distances.tsv
L=$LEGACY/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads
/usr/bin/time -v -o logs/F.compare.time \
python $B/between_genes.py compare --evidence $E \
    --rows genome/iso1/iso1.genome_evidence.tsv \
    --introns genome/iso1/iso1.genome_intron_support.tsv \
    --distances compare/distances.tsv \
    --legacy all=$L.numspannedjunctions.tsv \
    --legacy no_alternate=$L.no_alternate.numspannedjunctions.tsv \
    --legacy no_non_overlapping=$L.no_non_overlapping.numspannedjunctions.tsv \
    --out compare/between_genes
}

step_G() {
if [ "$(cat logs/C.new_XA_places_added.txt)" = "0" ]; then
    echo "step G is skipped: XA_places_added of tags/new.summary.json is 0" | tee logs/G.skipped.txt
    return 0
fi
head -21 tags/new.made.tsv > logs/G.first_lines_of_new.made.tsv
/usr/bin/time -v -o logs/G.samtools_view.again.time samtools view -h bam/transcripts.bam \
    | /usr/bin/time -v -o logs/G.tag_places.again.time python $B/tag_places.py --made tags/new.made.again.tsv \
        --summary tags/new.summary.again.json \
    | /usr/bin/time -v -o logs/G.junction_evidence.time retrodetector junction-evidence --junctions $J --outdir evidence --prefix iso1.tags
cmp tags/new.made.tsv tags/new.made.again.tsv
cmp tags/new.summary.json tags/new.summary.again.json
ET=evidence/iso1.tags/iso1.tags.junction_evidence.tsv
cut -f3 $ET | tail -n +2 | sort -u > genome/read_names.tags.txt
/usr/bin/time -v -o logs/G.samtools_view.genome.time samtools view -N genome/read_names.tags.txt -o genome/supporting.tags.sam bam/genome.bam
/usr/bin/time -v -o logs/G.genome_evidence.time \
retrodetector genome-evidence --junctions $J --evidence $ET \
    --sam genome/supporting.tags.sam --outdir genome --prefix iso1.tags --probe 10
/usr/bin/time -v -o logs/G.with_tags.time \
python $S/with_tags.py --records genome/iso1/iso1.genome_intron_support.tsv \
    --with-tags genome/iso1.tags/iso1.tags.genome_intron_support.tsv --out compare/with_tags
/usr/bin/time -v -o logs/G.samtools_view.third.time samtools view bam/transcripts.bam \
    | /usr/bin/time -v -o logs/G.tag_places.third.time python $B/tag_places.py --made tags/new.made.third.tsv \
        --summary tags/new.summary.third.json \
    | /usr/bin/time -v -o logs/G.distances.time python $B/between_genes.py distances --evidence $ET --out compare/distances.tags.tsv
/usr/bin/time -v -o logs/G.compare.time \
python $B/between_genes.py compare --evidence $ET \
    --rows genome/iso1.tags/iso1.tags.genome_evidence.tsv \
    --introns genome/iso1.tags/iso1.tags.genome_intron_support.tsv \
    --distances compare/distances.tags.tsv --out compare/between_genes.tags
}

step_left() {
set +x
{
printf 'path\tbytes\tlines\tsha256\n'
for f in bam/transcripts.bam bam/genome.bam tags/archive.made.tsv tags/new.made.tsv \
    evidence/iso1/iso1.junction_evidence.tsv evidence/iso1/iso1.junction_support.tsv \
    genome/read_names.txt genome/supporting.sam genome/iso1/iso1.genome_evidence.tsv compare/distances.tsv \
    tags/new.made.again.tsv tags/new.made.third.tsv evidence/iso1.tags/iso1.tags.junction_evidence.tsv \
    evidence/iso1.tags/iso1.tags.junction_support.tsv genome/read_names.tags.txt genome/supporting.tags.sam \
    genome/iso1.tags/iso1.tags.genome_evidence.tsv genome/iso1.tags/iso1.tags.genome_support.tsv \
    genome/iso1.tags/iso1.tags.genome_intron_support.tsv compare/distances.tags.tsv; do
    if [ ! -e $f ]; then continue; fi
    case $f in *.bam) lines=. ;; *) lines=$(wc -l < $f) ;; esac
    printf '%s\t%s\t%s\t%s\n' "$R/work/$f" "$(stat -c %s $f)" "$lines" "$(sha256sum $f | cut -d ' ' -f 1)"
done
} > logs/left_on_cluster.tsv
cat logs/left_on_cluster.tsv
find . -type f -printf '%s\t%p\n' | sort -k2 > logs/files_of_the_run_directory.tsv
du -sb index bam tags evidence genome compare | tee logs/bytes_on_scratch.txt
set -x
}

for step in $STEPS; do
    set +x; echo "===== step $step starts $(date -Is) ====="; SECONDS=0; set -x
    step_$step
    set +x; echo "step $step: $SECONDS seconds" | tee -a logs/main.seconds.${SLURM_JOB_ID:-none}.txt; set -x
done
(cd $C && git status --porcelain) > logs/main.checkout-status.${SLURM_JOB_ID:-none}.txt
set +x; date -Is; echo "MAIN_DONE steps: $STEPS"
```


The job script of step H (`provenance/scripts/paralog.sbatch`), whole: **[ran]**

```
#!/bin/bash
#SBATCH --job-name=rd010_paralog
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run010/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%A_%a.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run010/hpc/slurm/%x-%A_%a.err
# Run specification 010, step H: the paralog benchmark, made again. The specification says that
# each table is made on one core and that the three can run side by side: this is an array of
# three tasks, and task N runs the loop of the specification for the Nth of 150, 76, and 45.
# Added by the HPC agent: /usr/bin/time -v around the python command, and logs/.
set -euo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/run010/hpc/scripts/common.sh
S=$C/docs/dev/run-specs/010
B=$C/docs/dev/benchmarks
mkdir -p index bam tags evidence genome compare benchmark
mkdir -p logs
LENGTHS=(150 76 45)
which bwa samtools python
for length in ${LENGTHS[$((SLURM_ARRAY_TASK_ID - 1))]}; do
    /usr/bin/time -v -o logs/H.paralog_places.$length.time \
    python $B/paralog_places.py --seeds 11 12 13 14 15 --read-lengths $length \
        --out benchmark/calls_$length.tsv
    if cmp <(tail -n +3 benchmark/calls_$length.tsv) <(tail -n +3 $B/paralog_places/calls_$length.tsv); then
        echo "calls_$length.tsv equals the committed table" | tee logs/H.comparison.$length.txt
    else
        echo "calls_$length.tsv differs from the committed table" >&2
        echo "calls_$length.tsv differs from the committed table" > logs/H.comparison.$length.txt
        diff <(tail -n +3 benchmark/calls_$length.tsv) <(tail -n +3 $B/paralog_places/calls_$length.tsv) \
            > benchmark/difference_$length.txt || true
    fi
    { sed -n 2p benchmark/calls_$length.tsv; sed -n 2p $B/paralog_places/calls_$length.tsv; } > logs/H.second_lines.$length.txt
done
(cd $C && git status --porcelain) > logs/paralog.checkout-status.$SLURM_ARRAY_TASK_ID.txt
set +x; date -Is; echo "PARALOG_DONE"
```


## 4. The checksum checks of the inputs

The main job made these checks before step A, and would have ended if one had failed. **[ran]**

The two files of reads, against `downloads.sha256` of run report 001 (`provenance/run-logs/check.reads.txt`): **[ran]**

```
SRR10728584_1.fastq.gz: OK
SRR10728584_2.fastq.gz: OK
```

`TX` and `J`, against `left-on-cluster.tsv` of run report 005 (the digests asked for are in `run005.expected.sha256`) (`provenance/run-logs/check.run005_work.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa: OK
/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv: OK
```

The same two digests against those that the specification gives (`provenance/run-logs/check.specification.txt`): **[ran]**

```
the digests of TX and J in left-on-cluster.tsv of run report 005 are those of the specification
```

`GENOME`, against `left-on-cluster.tsv` of run report 004 (`run004.expected.sha256`) (`provenance/run-logs/check.run004_work.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa: OK
```

`OLD_TX_BAM`, against `merged_bams.sha256` of run report 001 (`provenance/run-logs/check.old_tx_bam.txt`): **[ran]**

```
results/BAMS/ncbi_dmel/ISO1/transcriptome/short/ncbi_dmel.ISO1.transcriptome.short.sorted.bam: OK
```

The three legacy lists, against `result-files.sha256` of run report 001 (`provenance/run-logs/check.legacy.txt`): **[ran]**

```
result-files/Summary/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads.no_alternate.numspannedjunctions.tsv: OK
result-files/Summary/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads.no_non_overlapping.numspannedjunctions.tsv: OK
result-files/Summary/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads.numspannedjunctions.tsv: OK
```

9 of 9 files hold. The inputs as `ls -l` gave them are in `provenance/run-logs/inputs.ls.txt`. **[ran]**


## 5. Deviations from the specification

1. **Step H ran as three tasks of an array job, beside the main job,** each task with the loop of the specification for one read length. The specification says that the three can run side by side. **[ran]**
2. **The standard error of the two `bwa mem` commands is in two files of their own** (`provenance/run-logs/B.bwa_mem.transcripts.stderr.txt` and `B.bwa_mem.genome.stderr.txt`) and not in the standard error of the job. Nothing of it is lost. **[ran]**
3. **`/usr/bin/time -v` is around each side of a pipe,** with `-o` to a file for each command, so that every `bwa`, `samtools`, `retrodetector`, and `python` command has a record of its own. `cut`, `tail`, `sort`, and `cmp` are not under it, and the specification does not ask for that. **[ran]**
4. **Step C writes two things more:** the four direct counts to `C.direct_counts.tsv`, and `XA_places_added` of the new summary to a file, from which the job script decides about step G. **[ran]**
5. **The two indexes were not deleted.** They hold 407 MB under `work/index/`. **[ran]**
6. **The memory asked for was more than was used:** 96 GB for the main job. `sacct` gives 55.5 GB as `MaxRSS` of its batch step, and the largest single command was `samtools collate` with 20.0 GB (section 14). **[ran]**
7. Nothing else differs: the commands, their options, and their order are those of the specification, no command was run twice, no file was changed to make a command pass, and no file of the checkout was changed. **[ran]**

## 6. Step A: the two indexes

`bwa index -p index/transcripts $TX` and `bwa index -p index/genome $GENOME` ended with status 0, in 1 minute 14 seconds and 1 minute 31 seconds (section 14). The standard error of both is in `provenance/slurm/rd010_main-41708237.err`. **[ran]**

## 7. Step B: the pairs, mapped as the rule says

The records of the two files, from `samtools flagstat`. Both files hold mapped records only (`samtools view -F 4`): **[ran]**

|  | `bam/transcripts.bam` | `bam/genome.bam` |
|---|---:|---:|
| Records | 87,315,431 | 78,941,969 |
| Primary | 30,694,240 | 78,362,603 |
| Secondary | 0 | 0 |
| Supplementary | 56,621,191 | 579,366 |
| Paired in sequencing | 30,694,240 | 78,362,603 |
| Properly paired | 21,222,334 | 77,629,280 |
| With mate mapped to a different reference | 7,925,974 | 329,724 |

**No secondary record in either file,** as the specification expects. In the alignment to the transcripts, 56,621,191 of 87,315,431 records (64.8%) are supplementary. **[ran]** `between_genes.py` says of this: with the workflow's options `bwa mem` writes every place of a read as a record. **[read]**

`bam/transcripts.flagstat.txt`, whole: **[ran]**

```
87315431 + 0 in total (QC-passed reads + QC-failed reads)
30694240 + 0 primary
0 + 0 secondary
56621191 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
87315431 + 0 mapped (100.00% : N/A)
30694240 + 0 primary mapped (100.00% : N/A)
30694240 + 0 paired in sequencing
15379578 + 0 read1
15314662 + 0 read2
21222334 + 0 properly paired (69.14% : N/A)
29292716 + 0 with itself and mate mapped
1401524 + 0 singletons (4.57% : N/A)
7925974 + 0 with mate mapped to a different chr
7917683 + 0 with mate mapped to a different chr (mapQ>=5)
```

`bam/genome.flagstat.txt`, whole: **[ran]**

```
78941969 + 0 in total (QC-passed reads + QC-failed reads)
78362603 + 0 primary
0 + 0 secondary
579366 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
78941969 + 0 mapped (100.00% : N/A)
78362603 + 0 primary mapped (100.00% : N/A)
78362603 + 0 paired in sequencing
39219258 + 0 read1
39143345 + 0 read2
77629280 + 0 properly paired (99.06% : N/A)
78278802 + 0 with itself and mate mapped
83801 + 0 singletons (0.11% : N/A)
329724 + 0 with mate mapped to a different chr
113808 + 0 with mate mapped to a different chr (mapQ>=5)
```

The last lines of the standard error of `bwa mem` for the transcripts (`provenance/run-logs/B.bwa_mem.transcripts.stderr.txt` has all of it): **[ran]**

```
[main] Version: 0.7.17-r1188
[main] CMD: bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t 32 -R @RG\tID:SRR10728584\tSM:ISO1\tPL:ILLUMINA index/transcripts /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads/SRR10728584_1.fastq.gz /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads/SRR10728584_2.fastq.gz
[main] Real time: 666.376 sec; CPU: 9972.779 sec
```

The last lines of the standard error of `bwa mem` for the genome (`provenance/run-logs/B.bwa_mem.genome.stderr.txt` has all of it): **[ran]**

```
[main] Version: 0.7.17-r1188
[main] CMD: bwa mem -K 100000000 -t 32 -R @RG\tID:SRR10728584\tSM:ISO1\tPL:ILLUMINA index/genome /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads/SRR10728584_1.fastq.gz /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads/SRR10728584_2.fastq.gz
[main] Real time: 673.337 sec; CPU: 13910.886 sec
```


## 8. Step C: the tags, in the archived alignment and in the new one

`tags/audit.tsv`, whole, with its columns as lines: **[ran]**

|  | `archive` | `new` |
|---|---:|---:|
| `records` | 80,475,773 | 87,315,431 |
| `records_with_XA` | 0 | 0 |
| `records_with_XA_counted_directly` | 0 | 0 |
| `records_with_SA` | 66,052,819 | 71,200,271 |
| `records_with_SA_counted_directly` | 66,052,819 | 71,200,271 |
| `same` | yes | yes |
| `XA_places` | 0 | 0 |
| `XA_places_that_a_record_has` | 0 | 0 |
| `XA_places_added` | 0 | 0 |
| `XA_places_named_again` | 0 | 0 |
| `SA_places` | 1,177,239,852 | 1,334,758,502 |
| `SA_places_that_a_record_has` | 1,177,239,852 | 1,334,758,502 |
| `SA_places_without_a_record` | 0 | 0 |

The direct counts of `samtools view -c -d XA` and `-d SA`, as the job script recorded them (`provenance/run-logs/C.direct_counts.tsv`): **[ran]**

```
old_xa	0
old_sa	66052819
new_xa	0
new_sa	71200271
```

`tags/archive.summary.json`, whole: **[ran]**

```
{
  "reads": 14753873,
  "records": 80475773,
  "records_with_XA": 0,
  "XA_places": 0,
  "XA_places_that_a_record_has": 0,
  "XA_places_added": 0,
  "XA_places_named_again": 0,
  "records_with_SA": 66052819,
  "SA_places": 1177239852,
  "SA_places_that_a_record_has": 1177239852,
  "SA_places_without_a_record": 0,
  "records_written": 80475773
}
```

`tags/new.summary.json`, whole: **[ran]**

```
{
  "reads": 16047882,
  "records": 87315431,
  "records_with_XA": 0,
  "XA_places": 0,
  "XA_places_that_a_record_has": 0,
  "XA_places_added": 0,
  "XA_places_named_again": 0,
  "records_with_SA": 71200271,
  "SA_places": 1334758502,
  "SA_places_that_a_record_has": 1334758502,
  "SA_places_without_a_record": 0,
  "records_written": 87315431
}
```

**The expectation holds in both alignments:** no record with an `XA` tag, `XA_places_added` of 0, and `SA_places_without_a_record` of 0. Every audited `SA` entry had a corresponding alignment record, in the archived alignment and in the new one, and the two do not differ in any of this. `tag_audit.py` says `same` `yes` for both: the summaries' counts of tagged records are the direct counts. `tags/archive.made.tsv` and `tags/new.made.tsv` have 1 line each, the header. **[ran]**

The two alignments differ in size: the archived one has 80,475,773 records of 14,753,873 read names, and the new one 87,315,431 records of 16,047,882 read names. **[ran]** The specification names two differences of the command (`-R` and `-K 100000000`), and the transcripts are of another file of the same annotation. I did not look for which of these makes the difference. **[read]**

**Step G was not run:** `XA_places_added` of `tags/new.summary.json` is 0 (`provenance/run-logs/G.skipped.txt`). **[ran]**


## 9. Step D: the evidence at the junctions

The line that the command printed (standard error of the job, `provenance/slurm/rd010_main-41708237.err`): **[ran]**

```
Read 87315431 alignment records. 99435 records from 51509 molecules cross a junction. Junctions with at least 10 supporting molecules: 495, in 179 genes.
```

`evidence/iso1/iso1.junction_evidence.summary.json`, whole: **[ran]**

```
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv",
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

99,435 of 87,315,431 records cross a junction, in 100,269 rows of 51,509 molecules. 59,533 of the supporting records are supplementary and 39,902 primary. 2,402 junctions have support, and 495 have ten molecules, in 387 transcripts of 179 genes. **[ran]**


## 10. Step E: the genome records of the supporting reads, and the genome stage

The lines that the command printed: **[ran]**

```
Looked up 100269 evidence rows of 51509 molecules in 75553 genome alignment records. 7251 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 370, of 495 before. 363 of them meet it with the molecules that are shown to lack the intron there.
Warning: 10 of 51509 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
```

`genome/iso1/iso1.genome_evidence.summary.json`, whole: **[ran]**

```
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

The genome records: **[ran]**

| Genome records | Count |
|---|---:|
| Read (`genome/supporting.sam`) | 107,090 |
| Used | 75,553 |
| Secondary | 0 |
| Of other reads | 31,537 |
| **Of another length** | **0** |
| Unmapped | 0 |

**No genome record is of another length,** so there are no ten records to report. `samtools view -N` chooses by read name, and a read name is that of both mates, so the file holds 31,537 records of mates that the evidence table does not name. **[ran]** That those are the other mates is **[inferred]** from the count's name and the way the file was made.

Molecules: 51,509. Molecules with a genome record: 51,499, so 10 have none. **[ran]**

The rows and the pairs of a molecule and a junction, by category: **[ran]**

| Category | Rows | Share | Pairs of a molecule and a junction | Share |
|---|---:|---:|---:|---:|
| `parent_with_intron` | 9,687 | 9.7% | 7,251 | 9.8% |
| `parent_without_intron` | 1,147 | 1.1% | 927 | 1.3% |
| `elsewhere` | 85,668 | 85.4% | 62,729 | 85.1% |
| `unclear` | 353 | 0.4% | 269 | 0.4% |
| `not_aligned` | 3,414 | 3.4% | 2,560 | 3.5% |
| All | 100,269 |  | 73,736 |  |

What meets the minimum of ten molecules, before the genome stage, after it, and on resolved molecules alone. The summary counts genes by a junction before and after, and by an intron after. The two counts of genes that it does not have are counted here from `genome/iso1/iso1.genome_intron_support.tsv` (`met_min_support_before` and `resolved_meets_min_support`): **[ran]**

|  | With support | Meet the minimum before | Meet it after | Meet it on resolved molecules alone |
|---|---:|---:|---:|---:|
| Junctions | 2,402 | 495 | 370 | 363 |
| Introns | 1,018 | 240 | 184 | 179 |
| Genes, by a junction | . | 179 | 125 | not in the summary |
| Genes, by an intron | . | 187 (counted from the table of introns) | 134 | 129 (counted from the table of introns) |

125 junctions no longer meet the minimum. The support table has 2,402 junctions. **[ran]**

| Count of the summary | Introns |
|---|---:|
| `introns_of_several_transcripts` | 507 |
| `introns_meeting_min_support_with_no_junction_that_does` | 9 |
| `introns_not_meeting_min_support_with_a_junction_that_does` | 0 |

From `genome/iso1/iso1.genome_intron_support.tsv`, the introns by `junction_informative`: **[ran]**

| `junction_informative` | Introns with support | Introns that meet the minimum |
|---|---:|---:|
| `yes` | 1,018 | 184 |
| `no` | 0 | 0 |
| `unknown` | 0 | 0 |

Summed over the introns, 52,620 supporting molecules are resolved and 1,805 are not (columns `resolved_molecules` and `unresolved_molecules`; a molecule at two introns is counted at both). **[ran]**


The specification offers no number for these counts and says that on simulated pairs few molecules are resolved. **[read]** Here most supporting molecules are resolved: of the 184 introns that meet the minimum, 179 meet it on resolved molecules alone, and of the 370 junctions, 363. **[ran]** Most of them are resolved as `elsewhere`, which says where a read aligned and establishes no copy. **[read]** (the specification)

## 11. Step F: molecules that count for two genes

**This step describes, and it is no rule.** A molecule that fits another gene better is not thereby shown to come from it, and an intron that would lose its call is not thereby shown to be wrong. The comparison is among the rows of the evidence table, which are the records that cross a junction. **[read]** (the specification)

Neither command stopped with a message. **[ran]**

The lines that the two commands printed: **[ran]**

```
99435 records of evidence/iso1/iso1.junction_evidence.tsv
184 introns called in 134 genes. 31 of the introns have a supporting molecule with a row at another gene.
```

`compare/between_genes.summary.json`, whole: **[ran]**

```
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

`compare/between_genes.legacy.tsv`, whole: **[ran]**

| `list` | `genes` | `with_a_row_here` | `called_before_the_genome_stage` | `called_here` | `called_here_and_not_in_the_list` |
|---|---:|---:|---:|---:|---:|
| `all` | 99 | 98 | 97 | 97 | 37 |
| `no_alternate` | 56 | 55 | 55 | 55 | 79 |
| `no_non_overlapping` | 97 | 97 | 97 | 97 | 37 |

What the specification asks to state, from the summary: **[ran]**

|  | Count |
|---|---:|
| Molecules of the evidence table | 51,509 |
| Molecules with a row at two or more genes | 4,562 |
| Molecules that count for two or more genes | 4,495 |
| **Shared molecules:** supporting molecules with a row at another gene, by either mate | 4,542 |
| Called introns that have one | 31 of 184 |
| Called genes that have one | 28 of 134 |
| **Competition within a mate:** supporting molecules of which one mate has a row at an intron and at another gene | 4,253 |
| Called introns that have one | 30 of 184 |
| Called genes that have one | 27 of 134 |

The two rules of the script, neither of them the package's. "Without elsewhere better" leaves out the molecules that fit another gene better. "On here best" is the stricter rule: count a molecule if no mate supporting this intron also has a competing junction record at another gene, or if the within-mate comparison favors this gene. A molecule is `only_here` when no same-mate comparison is possible, and its other mate can still have a row at another gene. **[read]** (`docs/dev/benchmarks/between_genes.py`)

The called introns and genes that would still meet the minimum under each rule, by the two measures: **[ran]**

|  | Called | Still meet: without elsewhere better, by edit | On here best, by edit | Without elsewhere better, by edit and clips | On here best, by edit and clips |
|---|---:|---:|---:|---:|---:|
| Introns called | 184 | 184 | 176 | 183 | 175 |
| Genes called | 134 | 134 | 126 | 133 | 125 |

Pairs of genes with a molecule at both: 38; with both genes called: 18; with the minimum support at both: 13. `genes_called_before_the_genome_stage` is 187, which is the count of genes by an intron that section 10 takes from the table of introns (187). **[ran]**

The ten pairs of genes with the most molecules at both, as rows of `compare/between_genes.gene_pairs.tsv` (all 38 pairs are in the folder). They are in the order of `molecules_at_both`, and pairs with the same number stay in the order of the file: **[ran]**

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

The ten pairs hold 4,573 of the 4,659 molecules at both genes of a pair, summed over the 38 pairs. **[ran]**

The supporting molecules of the 184 called introns, summed over the introns, by how they fit (`compare/between_genes.introns.tsv`; a molecule at two introns is counted at both). "Only here" is `only_here`, as described above: **[ran]**

| Measure | Supporting | Only here | Here better | Alike | Elsewhere better | Mates disagree |
|---|---:|---:|---:|---:|---:|---:|
| By edit | 53,476 | 44,853 | 3,794 | 407 | 3,789 | 633 |
| By edit and clips | 53,476 | 44,853 | 3,867 | 375 | 3,814 | 567 |


The legacy lists are of another program, with other rules, on the transcripts of another file of the same annotation. A gene in one list and not in the other says nothing by itself. **[read]** (the specification)

## 12. Step G: with the places of tags added

**Skipped, for the reason that the specification gives:** `XA_places_added` of `tags/new.summary.json` is 0, so counting with the places of tags and counting records are the same thing for the new alignment. No file of step G exists. **[ran]**

```
step G is skipped: XA_places_added of tags/new.summary.json is 0
```


## 13. Step H: the paralog benchmark, made again

The second line of each new table beside that of the committed one, and what the comparison from the third line on gave (`provenance/run-logs/H.second_lines.*.txt`, `H.comparison.*.txt`): **[ran]**

| Table | Second line, this run | Second line, committed | Second lines the same | From the third line on |
|---|---|---|---|---|
| `benchmark/calls_150.tsv` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.21.` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.16.` | no | calls_150.tsv equals the committed table |
| `benchmark/calls_76.tsv` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.21.` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.16.` | no | calls_76.tsv equals the committed table |
| `benchmark/calls_45.tsv` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.21.` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.16.` | no | calls_45.tsv equals the committed table |

**The three tables equal the committed ones** from the third line on, and there is no difference file. The second lines differ in one word: this run's `samtools` 1.16.1 uses htslib 1.21, and the committed tables name htslib 1.16. **[ran]**


## 14. Wall time and peak memory

Every `bwa`, `samtools`, `retrodetector`, and `python` command, from the records of `/usr/bin/time -v` (`provenance/time/`). Two commands of one pipe run at the same time, so their wall times are not to be added: **[ran]**

| Step | Command | Record | Wall time (h:mm:ss or m:ss) | Maximum resident set size, kB | GB | Exit status |
|---|---|---|---:|---:|---:|---:|
| A | `bwa index`, transcripts | `A.bwa_index.transcripts.time` | 1:14.27 | 134,064 | 0.13 | 0 |
| A | `bwa index`, genome | `A.bwa_index.genome.time` | 1:31.37 | 212,616 | 0.20 | 0 |
| B | `bwa mem`, transcripts, 32 threads | `B.bwa_mem.transcripts.time` | 11:06.45 | 2,808,288 | 2.68 | 0 |
| B | `samtools view -F 4 -b`, in the same pipe | `B.samtools_view.transcripts.time` | 11:06.49 | 10,764 | 0.01 | 0 |
| B | `bwa mem`, genome, 32 threads | `B.bwa_mem.genome.time` | 11:13.55 | 1,608,336 | 1.53 | 0 |
| B | `samtools view -F 4 -b`, in the same pipe | `B.samtools_view.genome.time` | 11:14.00 | 4,608 | 0.00 | 0 |
| B | `samtools flagstat`, transcripts | `B.flagstat.transcripts.time` | 0:42.80 | 4,992 | 0.00 | 0 |
| B | `samtools flagstat`, genome | `B.flagstat.genome.time` | 0:48.51 | 3,456 | 0.00 | 0 |
| C | `samtools view -c -d XA`, archived | `C.count.old_xa.time` | 1:37.00 | 6,144 | 0.01 | 0 |
| C | `samtools view -c -d SA`, archived | `C.count.old_sa.time` | 1:34.51 | 6,144 | 0.01 | 0 |
| C | `samtools view -c -d XA`, new | `C.count.new_xa.time` | 1:06.61 | 4,992 | 0.00 | 0 |
| C | `samtools view -c -d SA`, new | `C.count.new_sa.time` | 1:03.93 | 4,992 | 0.00 | 0 |
| C | `samtools collate -O -u`, archived | `C.collate.archive.time` | 38:37.16 | 21,014,144 | 20.04 | 0 |
| C | `samtools view -h`, in the same pipe | `C.samtools_view.archive.time` | 38:37.16 | 12,440 | 0.01 | 0 |
| C | `tag_places.py`, archived, in the same pipe | `C.tag_places.archive.time` | 38:38.01 | 1,503,452 | 1.43 | 0 |
| C | `samtools view -h`, new | `C.samtools_view.new.time` | 31:02.50 | 10,836 | 0.01 | 0 |
| C | `tag_places.py`, new, in the same pipe | `C.tag_places.new.time` | 31:03.29 | 1,572,428 | 1.50 | 0 |
| C | `tag_audit.py` | `C.tag_audit.time` | 0:00.12 | 12,288 | 0.01 | 0 |
| D | `samtools view -h` | `D.samtools_view.time` | 8:32.88 | 10,856 | 0.01 | 0 |
| D | `retrodetector junction-evidence`, in the same pipe | `D.junction_evidence.time` | 8:32.95 | 85,632 | 0.08 | 0 |
| E | `samtools view -N` | `E.samtools_view.time` | 0:53.58 | 7,296 | 0.01 | 0 |
| E | `retrodetector genome-evidence --probe 10` | `E.genome_evidence.time` | 0:07.74 | 728,764 | 0.70 | 0 |
| F | `samtools view` | `F.samtools_view.time` | 3:11.62 | 10,368 | 0.01 | 0 |
| F | `between_genes.py distances`, in the same pipe | `F.distances.time` | 3:11.66 | 226,580 | 0.22 | 0 |
| F | `between_genes.py compare` | `F.compare.time` | 0:02.29 | 326,500 | 0.31 | 0 |
| H | `paralog_places.py`, read length 150, one core | `H.paralog_places.150.time` | 13:13.10 | 341,252 | 0.33 | 0 |
| H | `paralog_places.py`, read length 76, one core | `H.paralog_places.76.time` | 16:02.57 | 476,176 | 0.45 | 0 |
| H | `paralog_places.py`, read length 45, one core | `H.paralog_places.45.time` | 19:56.59 | 608,400 | 0.58 | 0 |

The seconds of each step of the main job (`provenance/run-logs/main.seconds.41708237.txt`). Step H ran beside it in three tasks of one core each: **[ran]**

```
step checks: 44 seconds
step A: 165 seconds
step B: 1432 seconds
step C: 4504 seconds
step D: 513 seconds
step E: 61 seconds
step F: 194 seconds
step G: 0 seconds
step left: 18 seconds
```

Bytes on scratch by folder of the run directory, from `du -sb` (`provenance/run-logs/bytes_on_scratch.txt`): **[ran]**

```
407030030	index
14683753150	bam
5344	tags
15865611	evidence
69658591	genome
3266230	compare
```


## 15. Anything surprising

1. **`samtools collate` used 20 GB of memory,** far more than any other command. The specification warns of some gigabytes for `tag_places.py`, which used 1.4 GB and 1.5 GB. **[ran]**
2. **Step C took 75 of the 116 minutes of the main job:** 39 minutes for the archived alignment and 31 for the new one, for an audit that found what was expected. The genome stage of step E took 8 seconds. **[ran]**
3. **The archived alignment is smaller than the new one** by 6,839,658 records and 1,294,009 read names (section 8). I did not look for the cause. **[ran]**
4. **One pair of genes has 4,065 molecules at both,** and the 38 pairs together have 4,659 (a molecule at two pairs is counted at both). So the counts of molecules at two or more genes in step F are mostly the counts of that one pair. Both of its genes have one called intron. I did not look at what the genes are. **[ran]**
5. **Six of the ten pairs are the pairs among four genes,** each pair with 19 molecules, all of which fit both genes alike by both measures. **[ran]**
6. **Every intron with support is `junction_informative` `yes`,** so the split by `yes`, `no`, and `unknown` that the specification asks for has one line. **[ran]**
7. **Most supporting molecules are resolved,** where the specification expects few for simulated pairs (section 10). **[ran]**
8. The second line of the three tables of step H names htslib 1.21, and the committed tables name htslib 1.16. The tables are the same from the third line on. **[ran]**

## 16. Known limits

These are the limits that the specification states. **[read]**

- One sample of the strain of the reference, with pairs of 150 bases. Most runs of the lines of Tan et al. have mates of 45 to 75 bases. **[read]**
- No truth. **[read]**
- The legacy lists are of another program, with other rules for a pair and for other places of a read. **[read]**
- The edit distance of a record says how well the aligned part fits. The second measure adds the clipped bases. Neither is the score of the aligner, and neither was chosen from data. **[read]**
- `genome/supporting.sam` holds mapped records only, so a read without a genome record is `not_aligned` and counts. **[read]** Here 10 molecules have no genome record that could be used. **[ran]**

## 17. The files of this folder, and what stays on the cluster

| Path | What |
|---|---|
| `010-report.md` | this report |
| `bam/transcripts.flagstat.txt`, `bam/genome.flagstat.txt` | step B |
| `tags/audit.tsv`, `tags/archive.summary.json`, `tags/new.summary.json` | step C |
| `evidence/iso1/iso1.junction_evidence.summary.json` | step D: the summary |
| `genome/iso1/iso1.genome_evidence.summary.json` | step E: the summary |
| `genome/iso1/iso1.genome_support.tsv`, `genome/iso1/iso1.genome_intron_support.tsv` | step E: the support of each junction and of each intron (165,819 and 122,936 bytes) |
| `compare/between_genes.summary.json`, `compare/between_genes.legacy.tsv` | step F |
| `compare/between_genes.introns.tsv`, `compare/between_genes.gene_pairs.tsv` | step F: one line for each intron and for each pair of genes (93,537 and 2,336 bytes) |
| `benchmark/calls_150.tsv`, `benchmark/calls_76.tsv`, `benchmark/calls_45.tsv` | step H: the three tables. There is no difference file |
| `left-on-cluster.tsv` | path, size, line count, and SHA-256 of each file that stays on the cluster |
| `files.sha256` | SHA-256 of every file of this folder but itself |
| `provenance/scripts/` | the job scripts and the scripts that made this report |
| `provenance/slurm/` | standard output and standard error of every job |
| `provenance/run-logs/`, `provenance/time/` | the checks, the logs, and the records of `/usr/bin/time -v` |
| `provenance/environment/` | versions and the package lists |
| `provenance/report/` | the template of this report and the generated tables |
| `provenance/jobids.txt`, `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv` | the jobs |

Every table of points 4 and 5 of the deliverables is under 5 MB and is in the folder. Step G did not run, so point 6 has no file. **[ran]**

No FASTQ, BAM, or SAM file and no evidence table is in the folder. The repository's `.gitignore` leaves out folders named `logs`, so the logs of the run are under `provenance/run-logs/` and `provenance/time/`. **[ran]**

What stays on the cluster (10 files, 14,772,128,604 bytes), from `left-on-cluster.tsv`. A BAM file has no line count: **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/transcripts.bam` | 6,444,706,932 | . | `977144d303c5b86daa47c6ab138b50288242d2fbdaa682adfa74aca7b4b43907` |
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/genome.bam` | 8,239,041,040 | . | `a6fedf046a76b4969667d9e233497585dccd5cbdedbc98f73cdb0557c0fb9e34` |
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/tags/archive.made.tsv` | 72 | 1 | `ffe163e43d1e2be38894ff194d8726a967e8c37e763907f2d04319dba2e7ab4a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/tags/new.made.tsv` | 72 | 1 | `ffe163e43d1e2be38894ff194d8726a967e8c37e763907f2d04319dba2e7ab4a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv` | 15,726,350 | 100,270 | `7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4` |
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_support.tsv` | 129,883 | 2,403 | `08d502f17869a859ef442b6bd13ecbf10c8470c8860d1a470a50a02b60573bf6` |
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/read_names.txt` | 1,067,806 | 51,509 | `2c2f51aa0c8cb2f358a99408f9007ec4dda69b910250dffdcb8243001d6d22db` |
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/supporting.sam` | 48,722,748 | 107,090 | `c8cbfeefd0d77040014bc8e0411b03bba367a99164394975b0afd0ab2be5518f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv` | 19,569,032 | 100,270 | `4418876260605c17432bca850d2f798b01eb5f408728b05338883e0ebabba843` |
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/compare/distances.tsv` | 3,164,669 | 99,436 | `2916fa5cb1eed13e5113ed90b773bc941ae65db3b62497def96e45d49342f781` |


**The two indexes were not deleted** (`work/index/`, 407 MB), and they are not in the table. The run directory with the environments and the clone holds 16 GB on scratch (`du -sh`). **[ran]** Scratch is purged on Fridays of files older than 30 days, so the first purge that can take these files is that of Friday 15 January 2027. **[inferred]** (from the cluster's policy as I have it noted)
