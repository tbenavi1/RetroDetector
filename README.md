# RetroDetector

RetroDetector looks for candidate retrocopies in genomic DNA sequencing. A read that crosses two exons of a parent transcript can be evidence that a spliced copy exists in the genome. Paired-end short reads identify candidate parent genes. Long reads can also place the copy on a reference genome and produce a consensus sequence. A call in one sample establishes neither biological function nor population frequency.

The Snakemake workflow was developed with *Drosophila* data. The example includes two public samples that can be run independently. End-to-end validation of this revision and independent accuracy estimates are pending.

- [Getting started](docs/source/start.rst) and [example accessions](docs/source/example.rst)
- [Configuration](config/config.yaml), [detection logic](docs/source/pipeline.rst), and [output columns](docs/source/results.rst)
- [Preparing an annotation for any organism](docs/source/annotation.rst) from a genome FASTA plus GTF or GFF3
- [Development plan](docs/dev/PLAN.md)
- [Publication and public-data validation plan](docs/source/validation.rst)

## Authors

T. Rhyker Ranallo-Benavidez, James E. Titus-McQuillan, Taylor D. Conway, Rebekah L. Rogers.
