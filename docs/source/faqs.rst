Frequently asked questions
==========================

How do I add another library?
-----------------------------

Add an integer key under the existing sample and technology. For example,
two paired-end libraries and one HiFi library from the same biological sample
would look like this inside the configuration::

   fastqs:
     specimen_A:
       short:
         1: {1: reads/lib1_R1.fq.gz, 2: reads/lib1_R2.fq.gz}
         2: {1: reads/lib2_R1.fq.gz, 2: reads/lib2_R2.fq.gz}
       pacbio_hifi:
         1: reads/hifi.fq.gz

Can a single sample tell me that a retrocopy is fixed?
------------------------------------------------------

A call gives evidence in the sequenced material. Estimating frequency requires
multiple independent samples and a way to distinguish absence from insufficient
coverage. Expression and function require additional evidence.
