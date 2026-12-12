# Run report 008: a preflight of the reads of Tan et al. 2016

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/008-preflight-of-the-tan-2016-reads.md`

<!--INCLUDE:first-->

**Nothing was aligned, and no step of RetroDetector was run on these reads.** The files were fetched, their checksums were taken, and the script of the specification counted records, names, and lengths. No read was searched for anything, and I looked at no read. Section 16 says this in full. **[ran]**

Commit: `d71e78e1958d6f1ccb5a545b5bd9b30c86123b08` on `dev`, the merge of pull request 35, in a new clone. It holds the specification and `docs/dev/truth-sets/tan-2016/runs.tsv` as merged (pull requests 33 and 35 are both merged). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

Everything ran on 11 December 2026 (Mountain Standard Time, as the cluster has it), but for the twelve tables of the archive, which were fetched on 10 December 2026 between 23:51 and 23:56. **[ran]**

## 1. Short answers to the four questions

<!--INCLUDE:answers-->

## 2. Code, tools, and environment

- Commit `d71e78e1958d6f1ccb5a545b5bd9b30c86123b08` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, before and after the checksum job, after each summary job, and after the last job of the run (the `*checkout-status*` files of `run-logs/` are empty). **[ran]**
- A fresh environment with Python and nothing else: `conda create --override-channels -c conda-forge python=3.12`. Python 3.12.16. The package `retrodetector` is not installed in it. **[ran]**
- The `PATH` of every job is that environment and the system directories. No `bwa`, `minimap2`, `samtools`, `bowtie2`, or `blastn` is on it: the setup job looked for each and found none. **[ran]**
- curl 7.76.1, GNU coreutils 8.32 (`md5sum`, `sha256sum`, `cat`, `stat`, `cp`, `mv`), GNU diffutils (`cmp`), GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package list of the environment is in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. Commands, Slurm scripts, and jobs

`C` is the checkout, `T` is `$C/docs/dev/truth-sets/tan-2016`, and `S` is `$C/docs/dev/run-specs/008`. The run directory is `/scratch/rranallo-benavidez/retrodetector-work/run008/work`, which was new. Every job script is in `provenance/scripts/`, and every script that works in the run directory starts with the lines that the specification gives. `RUNS` was twelve accessions in every job. **[ran]**

<!--INCLUDE:jobs-->

The job ids, with what each was for (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

Step A, as it ran in job 41696594 (`provenance/scripts/fetch.sbatch`): **[ran]**

```sh
for run in $RUNS; do
    curl -sS --fail -o archive/$run.tsv \
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=run_accession,sample_accession,experiment_accession,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes" \
        || { rm -f archive/$run.tsv; echo "$run" >> logs/table_not_fetched.txt; }
done
```

Step B, the fetch of one file in the first pass, as it ran in the tasks of job 41697212 (`provenance/scripts/fetch_files.sbatch`). `SCHEME` is `https` if the directory `https://ftp.sra.ebi.ac.uk/vol1/fastq/` answers and `ftp` otherwise, and `location` is one entry of `fastq_ftp`: **[ran]**

```sh
curl -sS --fail --retry 3 --retry-delay 60 --connect-timeout 120 -o fastq/$name.part "$SCHEME://$location" \
    2> logs/fetch/$name.$pass.err || code=$?
if [ $code -eq 0 ]; then
    mv fastq/$name.part fastq/$name
fi
```

Step B, the checksums, as it ran in job 41697213 (`provenance/scripts/verify.sbatch`): **[ran]**

```sh
for run in $RUNS; do
    python $S/fastq_mates.py archive --run $run \
        --table archive/$run.tsv --fastq fastq --out status/$run.json
done 2> logs/archive.txt
```

The fetch of the correction (job 41704627, `provenance/scripts/correction_fetch.sbatch`) and of the first file that was fetched again (job 41707253, `provenance/scripts/refetch.sbatch`), inside a loop that tries again up to 200 times and takes the other scheme after an error. The file gets its name when it has the bytes of the archive's table: **[ran]**

```sh
curl -sS --fail -C - --connect-timeout 120 --speed-limit 1000 --speed-time 300 -o fastq/$name.part "$scheme://$location" \
    2>> logs/correction/$name.err || code=$?
```

The fetch of one byte range of the second file that was fetched again (jobs 41711417 and 41712201, `provenance/scripts/refetch_ranges.sbatch` and `refetch_ranges_rest.sbatch`), inside a loop that goes on from the next byte that is missing (`from`) and takes the other scheme after an error. A piece is added to the range only if HTTPS answered 206 and it has no more bytes than were asked for: **[ran]**

```sh
http=$(curl -sS --fail -r $from-$last --connect-timeout 120 --speed-limit 1000 --speed-time 300 -o $piece -w '%{http_code}' "$scheme://$location" \
    2>> $L/$name.range.$k.err) || code=$?
```

The `archive` command for one run, after the correction and after each file that was fetched again (`correction_fetch.sbatch` and `refetch_verify.sbatch`). It is the command of the specification for one run, with its standard error in a file of its own: **[ran]**

```sh
python $S/fastq_mates.py archive --run $run \
    --table archive/$run.tsv --fastq fastq --out status/$run.json 2> logs/refetch/$run.archive.txt
```

Step C, as it ran in the tasks of the `rd008_measure` jobs (`provenance/scripts/measure.sbatch`), one run a task: **[ran]**

```sh
/usr/bin/time -v -o logs/measure.$run.time \
python $S/fastq_mates.py measure \
    --status status/$run.json --out mates/$run.json 2> logs/measure.$run.txt
```

Step D, as it ran in each `rd008_summary` job (`provenance/scripts/summary.sbatch`), five times in all, the last in job 41717683: **[ran]**

```sh
python $S/fastq_mates.py summarize --runs $T/runs.tsv \
    --status status --mates mates --out preflight 2> logs/summarize.txt
```

## 4. Deviations from the specification, and additions

**Decided by Rhyker on 11 December 2026.** The specification says of a file that is missing or whose checksum differs: "fetched once more, and the command is run again for that run. Once, and no more." The four steps below go past that. I did not start any of them on my own: I reported and asked, and each was a decision of Rhyker. **[ran]**

1. **[ran]** **The correction.** After the first pass, five runs were not verified, each for a file that could not be fetched (section 6). Rhyker decided that the five are fetched again, `SRR018591` among them ("yes, submit the correction fetch and include SRR018591"). The fetch went on from the part that the first pass had left (`curl -C -`), took HTTPS and FTP in turn, and tried again up to 200 times. Then the `archive` command was run again for each of the five, `measure` for those that were verified, and `summarize` (jobs 41704627, 41704628, 41704629; section 7).
2. **[ran]** **`SRR835242_1.fastq.gz` was fetched again from its first byte.** After the correction it had the bytes of the archive's table and another MD5. Rhyker decided that it is fetched again from the first byte. I moved the file to `set-aside/SRR835242_1.fastq.gz.checksum_differs` with `mv -n`, and its status to `set-aside/SRR835242.status.checksum_differs.json`. Job 41707253 fetched the file on one connection, and the `archive`, `measure`, and `summarize` commands were run again (jobs 41710947, 41710948, 41710949; section 8).
3. **[ran]** **`SRR835228_2.fastq.gz` was fetched again from its first byte, in eight byte ranges at the same time.** After the correction it too had the bytes of the archive's table and another MD5. Rhyker decided that it is fetched again from the first byte, and asked for a faster way if there is one. I moved the file and its status to `set-aside/` as before. Jobs 41711417 and 41712201 fetched the file in ranges, from the location of the archive's table and from no other source, and put the ranges together in their order with `cat`. The `archive`, `measure`, and `summarize` commands were run again (jobs 41713492, 41713493, 41713494; section 8). The new file again had the bytes of the archive's table and another MD5, a third one.
4. **[ran]** **`SRR835228_2.fastq.gz` was put together from its two copies.** I compared the two copies byte by byte, found that they differ in five stretches of 201 bytes, and found in each stretch an error message of the archive's server in one copy (section 9). I reported that and proposed to put the file together from the two copies. Rhyker decided: "yes, try to repair the file from the two copies already on scratch. if the md5 doesn't match, then just consider that one a failed download and proceed with the report for the rest of the files". Job 41717680 moved the copy of the ranges to `set-aside/SRR835228_2.fastq.gz.checksum_differs.second`, copied it, and wrote the bytes of the copy of the correction into the three stretches where the copy of the ranges holds the message. The `archive`, `measure`, and `summarize` commands were run again (jobs 41717681, 41717682, 41717683; section 9). Nothing was fetched for it.
5. **[ran]** **A FASTQ file was moved, fetched, or written after a step B.** The specification says: "Do not fetch, move, or rewrite a FASTQ file between step B and step C." Each file of points 2 to 4 was moved out of `fastq/` after the `archive` command had given its run `checksum_differs`, and a new file was fetched or put together. No `measure` command had read any of them, since `measure` reads the files of verified runs only. For every run, no file of that run was fetched, moved, or rewritten between its last `archive` command and its `measure` command. Files of other runs were being fetched while some runs were measured. The `measure` command takes the MD5 of the bytes that it reads, and for every run that MD5 is the one of the status, for both files (section 11).
6. **[ran]** **No file with another MD5 is in the result.** The three copies of `set-aside/` are kept on scratch. They were read by `cmp`, by `md5sum` and `sha256sum`, by the scripts of point 7, and by the job of point 4, which took 603 bytes of one of them. They are in no status, no measurement, and no table. The file of point 4 counts only because the `archive` command gives it the archive's MD5.
7. **[ran]** **Scripts of mine that read bytes of the files, outside the specification:** `compare_bytes.py` (every stretch in which two copies differ), `stretch_bytes.py` (how many values of a byte a stretch has in each copy), and `stretch_message.py` (whether a stretch holds the message of the server, and the message). I ran the first in a job and the other two from the login node, where they read the stretches and, for the last, 300 bytes before and after each. Before `stretch_message.py` existed I counted the bytes of the seven stretches with few values by kind, and then printed four of them from the login node, which is how I read the message. Section 16 says what was printed and why it is no look at a read.

**My own errors and what they cost.** **[ran]**

8. **[ran]** **Job 41707254 failed on a line of my job script.** `refetch_verify.sbatch` looked for the name of the run between spaces in `RUNS`, which holds one accession on a line, did not find `SRR835242`, and ended with `SRR835242 is not a run of runs.tsv` before it wrote anything. The two jobs behind it (41707255, 41707256) were cancelled by Slurm. I corrected the line and submitted the script again (41710947). The script as first submitted is `provenance/report/refetch_verify.as-first-submitted.sbatch`. No file was fetched or changed by the failed job.
9. **[ran]** **I found the second file with another MD5 four hours later than I could have.** `SRR835228_2.fastq.gz` was whole at 09:23, and the `archive` command for its run ran at 13:18, when the other file of the run was whole: the command needs both. I could have taken the MD5 of the one file at 09:23 and asked about both files at once.
10. **[ran]** **The first job of the ranges ended with an error, as written.** The archive refused two of the eight connections of job 41711417 a hundred times each, so ranges 1 and 3 had no byte, the job ended with exit 1 (`the file is not complete`), and the three jobs behind it (41711418, 41711419, 41711420) were cancelled by Slurm. Job 41712201 fetched the two ranges in two parts each and put the file together, and the three jobs were submitted again (41713492, 41713493, 41713494).

**The first pass.** **[ran]**

11. **[ran]** **The first fetch job was cancelled, and the files were fetched by other job scripts.** Job 41696594 (`fetch.sbatch`) ran step A and then began to fetch the files one after the other on one connection, by FTP. It got about 0.5 to 0.6 MB a second: 866 MB of the first file in 24 minutes. The archive lists 48.4 GB, so the job would have needed about a day against its limit of 24 hours. Rhyker cancelled it at my request on 11 December at 00:19. No file was complete, and `logs/fetch.first-job.tsv` holds its header and no line. The part of the first file that it had fetched was overwritten by the next fetch. The two jobs that waited for it (41696595 and 41696596) never started and were cancelled by Slurm with it.
12. **[ran]** **The fetch as it then ran** is `fetch_files.sbatch` (job 41697212): one task for each run, six tasks at a time, and the two files of a run at the same time. The checksums are `verify.sbatch` (job 41697213), which holds the loop of the `archive` command as the specification gives it. Step A was not run again: the twelve tables of `archive/` are those of job 41696594.
13. **[ran]** **Tests of the rate, outside any job script.** Before I asked for the cancel I asked the archive from the login node for the first bytes of six files, with `curl -r` and `-o /dev/null`, for at most 40 seconds each: `SRR018522_1` by HTTPS and by FTP, and then, at the same time and by FTP, `SRR018522_1`, `SRR018522_2`, `SRR018591_1`, `SRR018592_1`, `SRR018593_1`, and `SRR933600_1`. Each request got between 7 and 22 MB. Nothing was written to a file and nothing was read. It showed that connections add up, which is why the fetch was split.
14. **[ran]** **HTTPS and FTP.** Each task of the first pass asked the directory `https://ftp.sra.ebi.ac.uk/vol1/fastq/` first and took FTP if that did not answer. Nine tasks found HTTPS and three FTP (section 6). The first job, on another node, was refused on port 443 and took FTP. The scheme of every fetch is in the `url` of `logs/fetch.tsv`.
15. **[ran]** **What "a fetch" was in the first pass.** One `curl` command for one file, to `NAME.part`, which gets its name only when curl ends without an error. `--retry 3` did not start a fetch again in any case of this run: curl ended at once with exit 7 or 18 (section 6). The scripts of the first pass do not go on from a part that is there, and do not change the scheme within a job.
16. **[ran]** **The second fetch of the specification** ("once, and no more") is in `verify.sbatch`: after the loop of the `archive` command, each run that is not verified gets each of its files that is missing fetched once more, one after the other, and the `archive` command is run once more for that run. The status of the first loop is kept in `run-logs/first-status/`.

**Additions and names.** **[ran]**

17. **[ran]** **Step C ran as one task for each run,** as the specification allows, with `/usr/bin/time -v` around the command. The standard error of each task is `logs/measure.RUN.txt`, and each summary job put the twelve together as `logs/measure.txt`, in the order of `runs.tsv`.
18. **[ran]** **The standard error of `summarize`** is kept as `logs/summarize.txt`. The specification does not ask for it.
19. **[ran]** **`logs/` is `run-logs/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.
20. **[ran]** **The first lines of the job scripts.** Each script has the three lines of the specification. Between the `mkdir` line and the `RUNS=` line it reads `common.sh`, which sets `T`, `S`, and the `PATH`, since `RUNS` needs `T`.
21. **[ran]** **The state after each step is kept.** `first-pass/`, `after-correction/`, `after-first-refetch/`, and `after-second-refetch/` hold the statuses, the measurements, the two tables, and the logs of the summary as they were, and `first-pass/` also holds the partial report and all its logs. Section 10 puts the five states side by side.
22. **[ran]** **A last job lists what is on scratch outside `fastq/`** (`set_aside_sums.sbatch`, job 41717684, and before the file was put together job 41713510): the size, MD5, and SHA-256 of the three copies of `set-aside/` and of the ranges of `fetch-ranges/`. It is `left-on-cluster.set-aside.tsv` in this folder, and the list of the earlier job is `run-logs/set_aside.before_the_repair.tsv`. For job 41717684 I added the name of the third copy to the loop of the script.
23. **[read]** **The specification of step B says that a third file "is read once".** No run has a third file, so that part of the command did nothing here.

## 5. Step A: what the archive lists

<!--INCLUDE:A-->

## 6. Step B in the first pass: the files and their checksums

This section is the first pass alone, as the partial report gave it. Sections 7 to 9 say what came after. **[ran]**

<!--INCLUDE:B-->

## 7. The correction

Job 41704627 ran its five tasks from 07:37 on 11 December. Four ended between 08:00 and 08:30, and the task of `SRR835228` at 13:18. **[ran]**

<!--INCLUDE:correction-->

**Two of the eight files that the correction completed had the bytes of the archive's table and another MD5.** Six had the archive's MD5. By the specification a run with such a file is `checksum_differs`, and a planned run that is not verified is a technical failure, so the preflight was still partial after the correction. **[ran]**

## 8. The two files that were fetched again from the first byte

<!--INCLUDE:refetch-->

## 9. Why the files had another MD5, and the file that was put together from its two copies

<!--INCLUDE:damage-->

**What the message is, as far as I can tell.** The text is an error of a program that was reading a file over HTTP and found that the connection closed before the length that it had been told ("Premature end of Content-Length delimited message body"). It stands inside files that I asked the archive for, over HTTPS and over FTP, and the `expected` and `received` numbers are of no request that my scripts made. So I take it that a program on the archive's side reads the file from a store of its own, that its read failed, and that it wrote its error into what it was sending me and then went on with the file. I did not ask the archive, and I know nothing of its servers beyond these bytes. **[inferred]**

**Why the size is right and the MD5 is not.** Each message stands in the place of as many bytes of the file as it has itself: the copies have the same size, and the bytes before and after a stretch are the same in both. A check of the size passes such a file. The MD5 of the `archive` command does not, and it is the only thing in this run that showed it. **[ran]**

**Why the two copies together are enough.** A message is in one copy at a place where the other copy has other bytes, and at no place in both. If the other copy has the bytes of the file there, the copy without any message is the file. That is what the next step tried, and the MD5 of the archive decided it. **[inferred]**

<!--INCLUDE:repair-->

<!--INCLUDE:now-->

## 10. The five states of the run

<!--INCLUDE:changes-->

## 11. Step C: the mates

<!--INCLUDE:C-->

## 12. Step D: the summary

<!--INCLUDE:D-->

## 13. Step E: run SRR018591

The criterion is that of the specification and no other. I looked at no read to decide it. **[read]**

<!--INCLUDE:E-->

<!--INCLUDE:E_answer-->

## 14. Step F: the depth of each line

The depth is the bases of the mates of the used runs over 168 Mb. It is of pairs only, and it is no measured depth of coverage. **[read]** (the specification)

<!--INCLUDE:F-->

## 15. Step G: resources

<!--INCLUDE:G-->

The `MaxRSS` that Slurm gives for the tasks of `rd008_measure` (section 3) is far higher than the maximum resident set size that `/usr/bin/time` gives here for the same commands. Slurm counts the file cache of the job, which is my reading and not something I measured. **[inferred]**

The times of the fetches, from section 3: the twelve tasks of the first pass ran from 00:20 to 02:35 on 11 December, and the checksum job with its second fetches from 02:43 to 05:40. The correction ran from 07:37 to 13:18. `SRR835242_1.fastq.gz` was fetched again on one connection from 10:41 to 13:20, which is 3.8 GB in 9,489 seconds, or 0.40 MB a second. `SRR835228_2.fastq.gz` was fetched again in ranges from 13:47 to 15:25, which is 9.8 GB in 98 minutes, or 1.67 MB a second, with at most six connections at a time. The job that put the file together from its two copies ran from 17:36 to 17:37. **[ran]**

## 16. What was and was not done with the reads

**Nothing was aligned.** No `bwa`, no `minimap2`, and no other aligner was run, on these reads or on anything else, and none was on the `PATH` of a job. No `retrodetector` command was run, and the package was not installed in the environment of this run. No read was searched for a sequence of a gene, a junction, or a primer, or for any other sequence: no `grep`, `zgrep`, or `zcat` was run on a FASTQ file, by a job or by me, and no file was decompressed but by the `measure` command of the specification. The compressed bytes of the seven stretches, with 300 bytes before and after, were searched in each copy for the first words of the server's message, `<Error><Code>ConnectionClosedException</Code>`, which is no sequence. **[ran]**

What was done with the files of the reads, all of it: **[ran]**

- **[ran]** `curl` fetched them, whole, from a part onward, or in byte ranges. `mv` gave a whole file its name, and `cat` put pieces of a range and the ranges of a file together in their order.
- **[ran]** `mv -n` moved the three copies with another MD5 out of `fastq/` into `set-aside/`.
- **[ran]** `cp` copied one of them, and a few lines of Python wrote 603 bytes of another copy into the copy, at three places (section 9).
- **[ran]** `fastq_mates.py archive` took the MD5 of the bytes of each file of a run, up to the first file that is missing.
- **[ran]** `fastq_mates.py measure` read the two files of each verified run record by record and kept the number of records, whether the names agree in order, and how many mates have each length. It keeps a name only where two names differ, and none differ, so no name of a read is in a file of this run.
- **[ran]** `cmp` compared each file of `set-aside/` with the new file of the same name, byte by byte, as compressed files, and printed the first byte that differs. The "line" that it prints is a count of newline bytes in the compressed bytes and no line of a read. Nothing was decompressed for it.
- **[ran]** `compare_bytes.py` did the same without stopping, and gave every stretch in which two copies differ. `stretch_bytes.py` counted, for each of the seven stretches and each copy, how many bytes are zero and how many values of a byte there are, and printed no byte.
- **[ran]** `tail`, `head`, and `md5sum` took the MD5 of the bytes of each range in two copies.
- **[ran]** **Seven stretches of about 200 bytes were printed, and they are no reads.** In each of the seven stretches one copy has 47 or 48 values of a byte, and the other copy 128 or more, as compressed bytes have (`run-logs/compare-bytes/FILE.stretch_bytes.tsv`). For the seven with few values I counted the letters, digits, spaces, and other bytes, and printed the counts. Then I printed four of them from the login node, and each was the message of section 9. Later `stretch_message.py` wrote the message of all seven into `run-logs/compare-bytes/FILE.message.tsv`, from its first character to its last, and section 9 shows one. The files are compressed, so no read is readable in these bytes, and what was printed is text of the server. No byte of a copy without the message was printed, and no byte outside a message.
- **[ran]** `md5sum`, `sha256sum`, `stat`, `ls`, and `du` were run on the files, for the lists of what stays on the cluster and the sizes.
- **[ran]** From the login node, the first bytes of six files were asked for and sent to `/dev/null`, to measure the rate (section 4, point 13).

I opened no FASTQ file to look at it, and I did not open the supplemental tables of the paper. The runs are the twelve of `runs.tsv`. **[ran]**

This report says what the files are. It says nothing about what is in the reads. **[read]** (the specification)

## 17. Anything surprising

1. **[ran]** **The archive's server wrote its own error message into files that it sent** (section 9). Seven messages of 199 or 201 bytes are in three copies: two in the first copy of `SRR835242_1.fastq.gz` (3.8 GB), two in the first copy of `SRR835228_2.fastq.gz` (9.8 GB), and three in its second copy. Each of these copies has the size of the archive's table.
2. **[ran]** **curl reported nothing.** The table of section 9 gives the transfer that brought each message. Among them are transfers that curl ended with exit 0, and no message is at the first or the last byte of a transfer, so it is no matter of pieces that were put together wrongly. Messages came in transfers by HTTPS and by FTP.
3. **[inferred]** **Large files are the ones at risk.** The 22 files that had the archive's MD5 when they were first whole hold no message, since their MD5 is right. The three copies with messages are of the fourth largest and the largest file of the twelve runs. A file of 9.8 GB came with two messages once and with three once, so fetching it whole a third time had no good chance to give a clean copy. I did not count the bytes of all transfers, and seven messages are few for a rate.
4. **[inferred]** **Anything fetched from this archive needs its MD5 checked,** and a right size proves nothing. That holds for any other download from this archive too. I did not check how the downloads of earlier runs were verified.
5. **[ran]** **The archive took six connections of eight.** In the fetch in ranges, two of the eight ranges were refused a hundred times each (curl exit 7 by HTTPS, exit 56 by FTP), while five of the other six were whole after one transfer and the sixth after one refusal. When four ranges were complete, the second job asked for four parts: three were taken at once, and the fourth after 15 refusals (section 8).
6. **[ran]** **In the first pass, five of the twelve runs could not be fetched, each for a connection** that the server closed (curl exit 18) or refused (exit 7). Port 443 of `ftp.sra.ebi.ac.uk` answered at some times and not at others, within the same minute (section 6).
7. **[ran]** **The copies of a file agree everywhere else.** `SRR835228_2.fastq.gz` was fetched twice by different transfers, at different times, and its two copies of 9,800,891,033 bytes differ in 1,001 bytes, all of them in the five stretches.
8. **[ran]** **What the reads are like is in sections 1, 11, and 12,** and I add nothing to it here: this report says what the files are.

What I propose, and did not do: **[proposed]**

- **[proposed]** **A fetch for this archive should take the MD5 of each file as soon as the file is whole,** without waiting for the other file of the run. A later specification could say what is done with a file that has another MD5: fetched again in ranges, each range kept, and two copies compared, so that a file can be put together from ranges that agree. It could also allow a fetch that goes on from a part, so that none of this is a deviation.
- **[proposed]** **A review of the step that put `SRR835228_2.fastq.gz` together** (section 9). The file has the archive's MD5, which is the criterion of the specification. Whether a file that was put together from two copies may count is a decision for Rhyker and the review agent, and Rhyker has decided it for this run.
- **[proposed]** **The copies of `set-aside/` and the ranges of `fetch-ranges/` can be deleted** once this report is reviewed: they are in no result. I did not delete them. That is a decision for Rhyker.
- **[proposed]** **The freeze record of the Tan et al. reads can name the checksums of `left-on-cluster.tsv`,** which has the MD5 and the SHA-256 of each of the 24 files as they are on scratch.

## 18. Files

In `docs/dev/run-reports/008/`: **[ran]**

| Path | What it is |
|---|---|
| `008-report.md` | This report |
| `archive/RUN.tsv` | Step A: the archive's table of each run, as fetched |
| `status/RUN.json` | Step B: the status of each of the twelve runs, as the `archive` command wrote it last |
| `mates/RUN.json` | Step C: the measurement of each of the twelve runs, as the `measure` command wrote it |
| `preflight.runs.tsv`, `preflight.lines.tsv` | Step D: the two tables of the last `summarize` |
| `run-logs/` | The `logs/` of the run directory, whole. The repository ignores folders named `logs`, so it has this name here (section 4) |
| `run-logs/correction/`, `run-logs/refetch/`, `run-logs/refetch-ranges/` | Every attempt of the correction and of the two files that were fetched again |
| `run-logs/compare-bytes/`, `run-logs/repair/` | Where the copies differ, the messages of the server, and the file that was put together from its two copies |
| `left-on-cluster.tsv` | Path, size, MD5, and SHA-256 of each FASTQ file of `fastq/`, which stay on the cluster |
| `left-on-cluster.set-aside.tsv` | The same for the files of `set-aside/` and `fetch-ranges/`, which stay on the cluster too and are in no result |
| `first-pass/` | The first pass: the partial report, and its statuses, measurements, tables, and logs |
| `after-correction/`, `after-first-refetch/`, `after-second-refetch/` | The statuses, measurements, tables, and summary logs as they were after the correction and after each of the two files was fetched again. The last also has the logs of the `archive` command and of `cmp` for the copy of the ranges |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of every job and task |
| `provenance/environment/` | Versions and the package list of the environment |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report, the tables that were put into it, and the scripts as they were for the partial report or as first submitted |

No FASTQ file is in the folder. The files that stay on the cluster under `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/`, <!--LEFT_COUNT--> (`left-on-cluster.tsv`; the MD5 is the one that `md5sum` gave in the last summary job, and the SHA-256 is from the same job): **[ran]**

<!--LEFT_TABLE-->

<!--INCLUDE:aside-->

Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, the first of these files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
