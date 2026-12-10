#!/bin/sh
# Cluster settings for the job scripts; edit the module names for your cluster.
# Account and partition: set SBATCH_ACCOUNT and SBATCH_PARTITION, or pass them to sbatch.
# Each job script sources this file from the repository root and calls the functions it needs.

site_r() {        # R, and the renv library built for its version
    module load R/R-4.5.2
    . hpc_boot/sbatch/renv_lib.sh
}

site_matlab() {
    module load software/matlab-R2024b
}
