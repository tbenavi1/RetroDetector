The second line of each new table beside that of the committed one, and what the comparison from the third line on gave (`provenance/run-logs/H.second_lines.*.txt`, `H.comparison.*.txt`): **[ran]**

| Table | Second line, this run | Second line, committed | Second lines the same | From the third line on |
|---|---|---|---|---|
| `benchmark/calls_150.tsv` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.21.` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.16.` | no | calls_150.tsv equals the committed table |
| `benchmark/calls_76.tsv` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.21.` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.16.` | no | calls_76.tsv equals the committed table |
| `benchmark/calls_45.tsv` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.21.` | `# bwa Version: 0.7.17-r1188. samtools 1.16.1. Using htslib 1.16.` | no | calls_45.tsv equals the committed table |

**The three tables equal the committed ones** from the third line on, and there is no difference file. The second lines differ in one word: this run's `samtools` 1.16.1 uses htslib 1.21, and the committed tables name htslib 1.16. **[ran]**
