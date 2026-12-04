Quick start
===========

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
