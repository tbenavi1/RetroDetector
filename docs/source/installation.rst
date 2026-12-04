Installation
============

Clone the workflow into your cluster project::

   git clone https://github.com/tbenavi1/RetroDetector.git
   cd RetroDetector

Use a cluster-provided Snakemake environment or follow the
`Snakemake installation guide <https://snakemake.readthedocs.io/en/stable/getting_started/installation.html>`_.
The workflow uses Conda rule environments in ``workflow/envs/`` for BWA
0.7.17, minimap2 2.24, SAMtools 1.16.1 and EMBOSS 6.6.0.
SAMtools and the HTSlib ``bgzip`` executable must be available for reference
preparation. Python is used throughout the analysis.

The matched-sample plotting rules also import Matplotlib, SciPy and R's
UpSetR. Their current rule environment declares only SAMtools. The
:doc:`validation` plan includes packaging these dependencies and recording
a tested workflow environment. See :doc:`start` for invocation.
