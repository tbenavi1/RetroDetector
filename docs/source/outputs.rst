Output sets and interrupted runs
================================

Every command writes several files that share a prefix in one output
directory. Together they are one output set, and the commands treat a set as
a unit.

Writing a set
-------------

* Files are prepared out of sight and moved into place only when the command
  has finished without error. A failed run leaves no new files.
* If any file of the set already exists, the command refuses to run, so one
  prefix never mixes results from two runs.
* ``--force`` replaces the whole previous set. The previous files are set
  aside while the new ones are moved in, and are put back if that does not
  complete.

One run per prefix
------------------

While a command works it holds its prefix with a hidden directory named
``.<prefix>.retrodetector-writing`` in the output directory. The directory
records which run owns it: the host, the process, the start time, and the
Slurm job when there is one.

A second run with the same prefix is refused for as long as that directory
exists. This holds with ``--force`` too. ``--force`` is about finished
outputs, and never takes the prefix from another run.

The directory is removed when the run ends, including when it fails, is
interrupted from the keyboard, or receives the termination signal that a
scheduler sends before it kills a job.

After a killed run
------------------

A run that is killed outright, for example for exceeding its memory limit,
cannot clean up. Its reservation stays behind. If it was killed while
replacing an existing set, the reservation may also hold the only copy of the
previous files. For that reason nothing removes a reservation as a side
effect, and later runs with the same prefix stop with a message that names
the owner.

Once the killed run is known to have ended, recover with::

   retrodetector recover-outputs --outdir <directory> --prefix <prefix>

This puts the previous outputs back, removes anything the interrupted run had
only partly published, and clears the reservation. Then the command can be
run again.

* If the run was on the same computer, the command checks for itself that the
  process has ended.
* If the run was on another computer, such as another node of a cluster, that
  cannot be checked. Confirm that the job has ended, then add
  ``--owner-has-ended``.
* It refuses while the owning process is still running on this computer.
* If the recovery is itself interrupted, run it again. Other runs with that
  prefix are refused until it has finished.

In a workflow manager that already guarantees one job per output, a rule can
call ``recover-outputs --owner-has-ended`` before the command, so that a job
restarted after being killed needs no manual step.
