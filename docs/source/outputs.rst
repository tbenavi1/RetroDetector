Run directories and interrupted runs
====================================

Every command writes the files of one run into one directory of its own,
``<outdir>/<prefix>/``. The file names inside start with the prefix too, so a
file stays recognizable when it is copied elsewhere::

   reference/
       dmel/
           dmel.multiexon.fa
           dmel.transcripts.tsv
           ...

The rule
--------

A run directory either does not exist or holds the complete result of one
run.

* The files are written into a hidden staging directory beside the final one,
  named ``.<prefix>.tmp-<random>``. When the command has finished without
  error, the staging directory is renamed to ``<prefix>`` in a single step.
* A command refuses to start when its run directory already exists and is not
  empty. It never writes into, replaces, or removes a directory that holds
  results, and there is no option to make it do so.
* To run again, use another ``--prefix`` or ``--outdir``, or remove the old
  directory yourself first.

Read the files of a run only after its command has exited successfully. From
then on the directory is not changed by RetroDetector.

Failed, terminated, and killed runs
-----------------------------------

* A run that fails, or is interrupted from the keyboard, removes its staging
  directory. Nothing else was created, so nothing else needs undoing.
* A scheduler usually sends a termination signal before it kills a job. The
  commands treat that signal like a failure and try to remove the staging
  directory. This is an attempt. A job that is killed before the removal has
  finished leaves the directory, or part of it, behind.
* A run that is killed outright, for example for exceeding its memory limit,
  cannot clean up. Its staging directory stays.

A leftover staging directory is hidden, is never read by any command, and
does not block anything: the same prefix can be run again at once. It only
takes up space. Delete it once you know that the run it belonged to has
ended::

   rm -r <outdir>/.<prefix>.tmp-*

Runs that start together
------------------------

Two runs that are given the same new run directory both do their work, each
in its own staging directory. The first to finish publishes its result. The
other is refused at the end with a message that the directory already exists,
and removes its own staging directory. The published directory is always the
complete result of one of them, never a mixture.

That costs the work of the second run. Give concurrent jobs different
prefixes, or let a workflow manager ensure one job per output.

In a workflow
-------------

A workflow manager that re-runs a rule expects to recreate its outputs. Since
the commands do not replace a run directory, remove it in the rule before the
command, where the workflow manager guarantees that no other job writes the
same output::

   rm -rf reference/dmel reference/.dmel.tmp-*
   retrodetector prepare-annotation ... --outdir reference --prefix dmel

Snakemake removes the declared outputs of a rule before it runs the rule
again, which has the same effect for a directory declared with
``directory("reference/dmel")``.
