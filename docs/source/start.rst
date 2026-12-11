Quick start
===========

**There are two things in this repository, and they do not yet give the same
result.**

* **The legacy Snakemake workflow** (``workflow/``), which this page runs. It
  maps the reads and calls its own scripts. It does not call the package, and
  it has the known defects that the development plan lists, among them that
  reads of the parent gene can count as support for a junction.
* **The package commands** (``retrodetector prepare-annotation``,
  ``junction-evidence``, and ``genome-evidence``; see :doc:`annotation`,
  :doc:`evidence`, and :doc:`genome_evidence`). They are run by hand on the
  alignments that the workflow, or you, made. ``genome-evidence`` leaves out
  the reads of the parent gene. The workflow does not run it.

A table of the workflow and a table of the package are therefore two different
counts of the same reads.

Clone the repository into your cluster project and work from its root.
Some rules call scripts relative to this directory. See :doc:`installation`
for software dependencies.

#. Stage a genome, its matching annotated transcript FASTA and whole-genome DNA
   reads. :doc:`example` lists public fly datasets.
#. Edit ``config/config.yaml`` to point to those files. Use separate sample
   keys for separate biological samples. See :doc:`config`.
#. Check the requested targets from the repository root after staging the files::

      snakemake --snakefile workflow/Snakefile --cores 1 --dry-run all

#. Run inside a Slurm allocation with Conda available. The following command
   uses the CPU count granted by an allocation requested with
   ``--cpus-per-task``::

      snakemake --snakefile workflow/Snakefile --use-conda --cores "${SLURM_CPUS_PER_TASK:?}" all

Start with the branch-specific tables in :doc:`results`. The public-data runs
and cluster resource estimates for this revision are pending.
