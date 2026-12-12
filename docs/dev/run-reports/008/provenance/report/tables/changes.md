The five states are: after the first pass (`first-pass/`), after the correction (`after-correction/`), after the first file was fetched again (`after-first-refetch/`), after the second file was fetched again (`after-second-refetch/`), and now, after that file was put together from its two copies (the folder itself). The status of each run in each (`status/RUN.json`): **[ran]**

| Line | Run | Planned | first pass | after the correction | after the first file fetched again | after the second file fetched again | now |
|---|---|---|---|---|---|---|---|
| 303 | `SRR835228` | yes | `file_missing` | `checksum_differs` | `checksum_differs` | `checksum_differs` | `verified` |
| 306 | `SRR835242` | yes | `file_missing` | `checksum_differs` | `verified` | `verified` | `verified` |
| 335 | `SRR018521` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 335 | `SRR018522` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 380 | `SRR018592` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 380 | `SRR018593` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 380 | `SRR018591` | if_the_preflight_passes | `file_missing` | `verified` | `verified` | `verified` | `verified` |
| 399 | `SRR933575` | yes | `file_missing` | `verified` | `verified` | `verified` | `verified` |
| 427 | `SRR933577` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 437 | `SRR835333` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 714 | `SRR933588` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 859 | `SRR933600` | yes | `file_missing` | `verified` | `verified` | `verified` | `verified` |

`used` and `state` of each run in each (`preflight.runs.tsv`): **[ran]**

| Line | Run | first pass | after the correction | after the first file fetched again | after the second file fetched again | now |
|---|---|---|---|---|---|---|
| 303 | `SRR835228` | `no`, `technical_failure` | `no`, `technical_failure` | `no`, `technical_failure` | `no`, `technical_failure` | `yes`, `ok` |
| 306 | `SRR835242` | `no`, `technical_failure` | `no`, `technical_failure` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 335 | `SRR018521` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 335 | `SRR018522` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 380 | `SRR018592` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 380 | `SRR018593` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 380 | `SRR018591` | `no`, `did_not_pass` | `yes`, `passed` | `yes`, `passed` | `yes`, `passed` | `yes`, `passed` |
| 399 | `SRR933575` | `no`, `technical_failure` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 427 | `SRR933577` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 437 | `SRR835333` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 714 | `SRR933588` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 859 | `SRR933600` | `no`, `technical_failure` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |

The 7 runs that neither the correction nor a fetch from the first byte touched: the line of `preflight.runs.tsv` is the same in all five states for 7, and the status and the measurement are the same files as after the first pass, byte for byte, for 7. **[ran]**

The 3 runs of the correction that were not fetched again after it: the line, the status, and the measurement are the same as after the correction for 3. **[ran]**

`SRR835242`, whose file was fetched again first: the line, the status, and the measurement are the same now as after that fetch. **[ran]**

The runs that are used for each line, in the five states (`preflight.lines.tsv`): **[ran]**

| Line | first pass | after the correction | after the first file fetched again | after the second file fetched again | now |
|---|---|---|---|---|---|
| 303 | . | . | . | . | SRR835228 |
| 306 | . | . | SRR835242 | SRR835242 | SRR835242 |
| 335 | SRR018521, SRR018522 | SRR018521, SRR018522 | SRR018521, SRR018522 | SRR018521, SRR018522 | SRR018521, SRR018522 |
| 380 | SRR018592, SRR018593 | SRR018592, SRR018593, SRR018591 | SRR018592, SRR018593, SRR018591 | SRR018592, SRR018593, SRR018591 | SRR018592, SRR018593, SRR018591 |
| 399 | . | SRR933575 | SRR933575 | SRR933575 | SRR933575 |
| 427 | SRR933577 | SRR933577 | SRR933577 | SRR933577 | SRR933577 |
| 437 | SRR835333 | SRR835333 | SRR835333 | SRR835333 | SRR835333 |
| 714 | SRR933588 | SRR933588 | SRR933588 | SRR933588 | SRR933588 |
| 859 | . | SRR933600 | SRR933600 | SRR933600 | SRR933600 |

The depth at 168 Mb and the state of each line: **[ran]**

| Line | Depth: first pass | Depth: after the correction | Depth: after the first file fetched again | Depth: after the second file fetched again | Depth: now | State: first pass | State: after the correction | State: after the first file fetched again | State: after the second file fetched again | State: now |
|---|---:|---:|---:|---:|---:|---|---|---|---|---|
| 303 | 0.0x | 0.0x | 0.0x | 0.0x | 175.5x | `a_planned_run_failed` | `a_planned_run_failed` | `a_planned_run_failed` | `a_planned_run_failed` | `ok` |
| 306 | 0.0x | 0.0x | 70.3x | 70.3x | 70.3x | `a_planned_run_failed` | `a_planned_run_failed` | `ok` | `ok` | `ok` |
| 335 | 16.2x | 16.2x | 16.2x | 16.2x | 16.2x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 380 | 18.3x | 27.1x | 27.1x | 27.1x | 27.1x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 399 | 0.0x | 17.5x | 17.5x | 17.5x | 17.5x | `a_planned_run_failed` | `ok` | `ok` | `ok` | `ok` |
| 427 | 17.2x | 17.2x | 17.2x | 17.2x | 17.2x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 437 | 49.1x | 49.1x | 49.1x | 49.1x | 49.1x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 714 | 18.8x | 18.8x | 18.8x | 18.8x | 18.8x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 859 | 0.0x | 16.5x | 16.5x | 16.5x | 16.5x | `a_planned_run_failed` | `ok` | `ok` | `ok` | `ok` |
